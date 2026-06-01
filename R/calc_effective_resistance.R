library(terra)
library(igraph)
library(Matrix)


# ------------------------------------------------------------------------------
# Private helpers
# ------------------------------------------------------------------------------

.build_connections <- function(x, f, n = NULL) {
  stopifnot(is.numeric(f))
  if (inherits(x, "SpatRaster")) {
    if (!is.null(n)) {
      x <- .divide_masked_raster(x, n)
    } else {
      x <- terra::cells(r)
    }
  }
  if (is.numeric(x)) {
    x <- x[!x %in% f]
    fp_conn <- expand.grid(from = f, to = x)
    if (length(f) > 1) {
      f_conn <- as.data.frame(t(combn(f, 2)))
      names(f_conn) <- c("from", "to")
      fp_conn <- rbind(f_conn, fp_conn)
    }
    return(fp_conn)
  } else {
    stop("Data type of x not valid!")
  }
}

.get_adjacent_weights <- function(x, dir = c("rook", "bishop"), valid = NULL) {
  if (is.null(valid)) {
    valid <- terra::cells(x)
  } else {
    stopifnot(is.numeric(valid))
  }
  dir <- match.arg(dir)
  adj <- terra::adjacent(x, cells = valid, directions = dir,
                         pairs = TRUE, symmetrical = TRUE)
  adj <- adj[adj[, 1] %in% valid, ]
  adj <- adj[adj[, 2] %in% valid, ]
  
  w <- ((x[adj[, 1]] + x[adj[, 2]]) / 2)
  
  if (dir == "bishop") {
    w <- w * sqrt(2)
  }
  edge_list <- data.frame(from = adj[, 1], to = adj[, 2], weight = w)
  return(edge_list)
}

.graph_from_raster <- function(x, directions = c("rook", "queen")) {
  stopifnot(nlyr(x) == 1)
  directions <- match.arg(directions)
  
  valid <- terra::cells(x)
  
  edge_list <- .get_adjacent_weights(x, dir = "rook", valid = valid)
  if (directions == "queen") {
    edge_list <- edge_list |>
      rbind(.get_adjacent_weights(x, dir = "bishop", valid = valid))
  }
  
  el <- cbind(match(edge_list[, 1], valid), match(edge_list[, 2], valid))
  
  g <- graph_from_edgelist(el, directed = FALSE)
  E(g)$weight <- edge_list[, 3]
  V(g)$cid <- valid
  
  return(g)
}

.graph_to_laplacian <- function(x) {
  L <- igraph::laplacian_matrix(x, weights = 1 / E(x)$weight, sparse = TRUE)
  n <- nrow(L)
  Lr <- L[-n, -n]
  cholL <- Matrix::Cholesky(Lr, LDL = FALSE)
  return(cholL)
}


# ------------------------------------------------------------------------------
# Matrix calculations
# ------------------------------------------------------------------------------

#' Build the incidence matrix and compute effective resistances via
#' Cholesky-factored Laplacian solves.
#'
#' @param cholL  Cholesky factor of the reduced Laplacian (from
#'               \code{.graph_to_laplacian}).
#' @param v      Integer matrix with two columns (v1, v2): vertex-index pairs
#'               for which resistances are requested.  Must have no NA rows.
#' @param batch.size  Number of pairs solved per batch (trades memory for speed).
#'
#' @return Numeric vector of effective resistances, one value per row of \code{v}.
compute_resistance_matrix <- function(cholL, v, batch.size = 100) {
  n <- nrow(cholL) + 1   # full graph size (reduced Laplacian has n-1 rows)
  k <- nrow(v)
  
  # Build the full incidence matrix B  (n x k, ±1 per column)
  B <- sparseMatrix(
    i    = c(v[, 1], v[, 2]),
    j    = rep(seq_len(k), 2),
    x    = c(rep(1, k), rep(-1, k)),
    dims = c(n, k)
  )
  
  Br <- B[-n, , drop = FALSE]   # reduced incidence matrix (drop grounded row)
  
  # Solve in batches: Phi_r = L_r^{-1} B_r
  batches <- split(seq_len(k), ceiling(seq_len(k) / batch.size))
  
  R_list <- lapply(batches, function(idx) {
    Br_batch    <- Br[, idx, drop = FALSE]
    Phi_r_batch <- solve(cholL, Br_batch)
    
    # Restore grounded row (zeroed out)
    Phi_batch          <- matrix(0, nrow = n, ncol = length(idx))
    Phi_batch[-n, ]    <- as.matrix(Phi_r_batch)
    
    # Effective resistance = voltage drop across each pair
    Phi_batch[cbind(v[idx, 1], seq_along(idx))] -
      Phi_batch[cbind(v[idx, 2], seq_along(idx))]
  })
  
  unlist(R_list, use.names = FALSE)
}

#' Calculate pairwise effective resistances across a resistance raster.
#'
#' @param resistance_map  Single-layer \code{SpatRaster} of resistance values.
#' @param connections     Two-column data frame / matrix of cell-ID pairs
#'                        (source, target) for which resistance is requested.
#' @param directions      Connectivity rule passed to \code{.graph_from_raster}.
#' @param batch.size      Pairs solved per batch inside \code{compute_resistance_matrix}.
#'
#' @return Data frame with columns \code{from}, \code{to}, \code{resistance}.
calc_effective_resistance <- function(resistance_map,
                                      connections,
                                      directions  = c("rook", "queen"),
                                      batch.size  = 100) {
  g     <- .graph_from_raster(resistance_map, directions)
  g     <- largest_component(g)           # keep only the largest component
  cholL <- .graph_to_laplacian(g)
  
  # Map cell IDs in `connections` to vertex indices in `g`
  v1 <- match(connections[, 1], V(g)$cid)
  v2 <- match(connections[, 2], V(g)$cid)
  v  <- cbind(v1, v2)
  v  <- v[complete.cases(v), , drop = FALSE]
  
  if (nrow(v) == 0) stop("No valid point pairs found within the graph components.")
  
  Rvals <- compute_resistance_matrix(cholL, v, batch.size)
  
  data.frame(
    from       = V(g)$cid[v[, 1]],
    to         = V(g)$cid[v[, 2]],
    resistance = abs(Rvals)
  )
}


# library(terra)
# library(igraph)
# library(Matrix)
# 
# 
# .build_connections <- function(x, f, n = NULL){
#   stopifnot(is.numeric(f))
#   if (inherits(x, "SpatRaster")){
#     if (!is.null(n)){
#       x <- .divide_masked_raster(x,n)
#     } else {
#       x <- terra::cells(r)
#     }
#   }
#   if (is.numeric(x)){
#     x <- x[!x %in% f]
#     fp_conn <- expand.grid(from = f, to = x)
#     if (length(f) > 1) {
#       f_conn <- as.data.frame(t(combn(f,2)))
#       names(f_conn) <- c("from","to")
#       fp_conn <- rbind(f_conn, fp_conn)
#     }
#     return (fp_conn)
#   } else {
#     stop("Data type of x not valid!")
#   }
# }
# 
# .get_adjacent_weights <- function(x, dir = c("rook", "bishop"),
#                                   valid = NULL) {
#   if (is.null(valid)) {
#     valid <- terra::cells(x)
#   } else {
#     stopifnot(is.numeric(valid))
#   }
#   dir <- match.arg(dir)
#   adj <- terra::adjacent(x, cells = valid, directions = dir,
#                          pairs = TRUE, symmetrical = TRUE)
#   adj <- adj[adj[,1] %in% valid, ]
#   adj <- adj[adj[,2] %in% valid, ]
#   
#   w <- ((x[adj[,1]] + x[adj[,2]]) / 2)
#   
#   if (dir == "bishop") {
#     w <- w * sqrt(2)
#   }
#   edge_list <- data.frame(from = adj[,1], to = adj[,2], weight = w)
#   return (edge_list)
# }
# 
# .graph_from_raster <- function(x, directions = c("rook","queen")) {
#   stopifnot(nlyr(x) == 1)
#   directions = match.arg(directions)
#   
#   valid <-  terra::cells(x)
#   
#   edge_list <- .get_adjacent_weights(x, dir = "rook", valid = valid)
#   if (directions == "queen") {
#     edge_list <- edge_list |>
#       rbind(.get_adjacent_weights(x, dir = "bishop", valid = valid ))
#   }
#   
#   el <- cbind(match(edge_list[,1],valid), match(edge_list[,2],valid))
#   
#   # Graph (direkt als integer Indices)
#   g <- graph_from_edgelist(el, directed = FALSE)
#   E(g)$weight <- edge_list[,3]
#   V(g)$cid <- valid
#   
#   return (g)
# }
# 
# .graph_to_laplacian <- function(x) {
#   L <- igraph::laplacian_matrix(x, weights = 1/E(x)$weight, sparse = TRUE)
#   n <- nrow(L)
#   Lr <- L[-n, -n]
#   cholL <- Matrix::Cholesky(Lr, LDL = FALSE)
#   return (cholL)
# }
# 
# 
# compute_commute_distance <- function(result, p1, p2, coords) {
#   result <- result[result[,3]>0,]
#   base <- result[1,3]
#   result <- result[2:nrow(result),]
#   res_from <- result[result[,1]==p1,c(2,3)]
#   names(res_from) <- c("id","res")
#   res_to <- result[result[,1]==p2,c(2,3)]
#   names(res_to) <- c("id","res")
#   
#   res <- merge(res_from, res_to, by = "id")
#   res$total <- res$res.x + res$res.y
#   res$effect <- base - 1 / (1 / base + 1 / res$total)
#   res$normal <- (2*res$effect)/base
#   
#   res_plt <- res[,c("id","res.x", "res.y", "total","effect","normal")]
#   res_coord <- as.data.frame(coords[res$id,])
#   res_plt <- cbind(res_coord, res)
#   
#   res_plt <- vect(res_plt, geom = c("x", "y"), crs = crs("epsg:2056"))
#   names(res_plt) <- c("cid", "from_first", "to_last", "total","effect","normal")
#   
#   return(res_plt)
# }
# 
# 
# 
# # newer version - nrow(p) > 1 not verified
# calc_effective_resistance <- function(resistance_map,
#                                       connections,
#                                       directions = c("rook","queen"),
#                                       batch.size = 100) {
#   g <- .graph_from_raster(resistance_map, directions)
#   
#   # may be obsolete in future
#   g <- largest_component(g)
#   
#   # p <- .build_connections(r, focal_points, n = resolution)
#   cholL <- .graph_to_laplacian(g)
#   n <- nrow(cholL)+1
#   
#   v1 <- match(connections[,1], V(g)$cid)
#   v2 <- match(connections[,2], V(g)$cid)
#   v <- cbind(v1, v2)
#   v <- v[complete.cases(v), , drop = FALSE] # drop=FALSE maintains matrix structure
# 
#   k <- nrow(v)
#   if (k == 0) stop("No valid point pairs found within the graph components.")
#   
#   B <- sparseMatrix(
#     i = c(v[,1], v[,2]),
#     j = rep(seq_len(k), 2),
#     x = c(rep(1, k), rep(-1, k)),
#     dims = c(n, k)
#   )
#   
#   Br <- B[-n, , drop = FALSE]
#   
#   # --- batching with lapply ---
#   batches <- split(seq_len(k), ceiling(seq_len(k) / batch.size))
#   
#   R_list <- lapply(batches, function(idx) {
#     Br_batch <- Br[, idx, drop = FALSE]
#     
#     Phi_r_batch <- solve(cholL, Br_batch)
#     
#     # reconstruct Phi
#     Phi_batch <- matrix(0, nrow = n, ncol = length(idx))
#     Phi_batch[-n, ] <- as.matrix(Phi_r_batch)
#     
#     # compute resistances for this batch
#     Phi_batch[cbind(v[idx,1], seq_along(idx))] -
#       Phi_batch[cbind(v[idx,2], seq_along(idx))]
#   })
#   
#   # combine results
#   Rvals <- unlist(R_list, use.names = FALSE)
#   
#   result <- data.frame(
#     from = V(g)$cid[v[,1]],
#     to = V(g)$cid[v[,2]],
#     resistance = abs(Rvals)
#   )
#   
#   return(result)
# }
