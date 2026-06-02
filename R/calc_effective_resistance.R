library(terra)
library(igraph)
library(Matrix)


# ------------------------------------------------------------------------------
# Private helpers
# ------------------------------------------------------------------------------
.get_adjacent_weights <- function(x, dir = c("rook", "bishop"), valid = NULL) {
  if (is.null(valid)) {
    valid <- terra::cells(x)
  } else {
    stopifnot(is.numeric(valid))
  }
  dir <- match.arg(dir)
  adj <- terra::adjacent(x,
    cells = valid, directions = dir,
    pairs = TRUE, symmetrical = TRUE
  )
  adj <- adj[adj[, 1] %in% valid, ]
  adj <- adj[adj[, 2] %in% valid, ]

  w <- ((x[adj[, 1]] + x[adj[, 2]]) / 2)

  if (dir == "bishop") {
    w <- w * sqrt(2)
  }
  data.frame(from = adj[, 1], to = adj[, 2], weight = w)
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

  g <- igraph::graph_from_edgelist(el, directed = FALSE)
  E(g)$weight <- edge_list[, 3]
  V(g)$cid <- valid

  g
}

.graph_to_laplacian <- function(x) {
  l <- igraph::laplacian_matrix(x, weights = 1 / E(x)$weight, sparse = TRUE)
  n <- nrow(l)
  lr <- l[-n, -n]
  cholesky_laplacian <- Matrix::Cholesky(lr, LDL = FALSE)

  cholesky_laplacian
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
#' @param batch.size  Number of pairs solved per batch (trades memory for speed)
#'
#' @return Numeric vector of effective resistances, one value per row of
#' \code{v}.
compute_resistance_matrix <- function(cholesky_laplacian, v, batch_size = 100) {
  # full graph size (reduced Laplacian has n-1 rows)
  n <- nrow(cholesky_laplacian) + 1
  k <- nrow(v)

  # Build the full incidence matrix B  (n x k, ±1 per column)
  b <- sparseMatrix(
    i    = c(v[, 1], v[, 2]),
    j    = rep(seq_len(k), 2),
    x    = c(rep(1, k), rep(-1, k)),
    dims = c(n, k)
  )

  br <- b[-n, , drop = FALSE] # reduced incidence matrix (drop grounded row)

  # Solve in batches: Phi_r = L_r^{-1} B_r
  batches <- split(seq_len(k), ceiling(seq_len(k) / batch_size))

  r_list <- lapply(batches, function(idx) {
    br_batch <- br[, idx, drop = FALSE]
    phi_r_batch <- solve(cholesky_laplacian, br_batch)

    # Restore grounded row (zeroed out)
    phi_batch <- matrix(0, nrow = n, ncol = length(idx))
    phi_batch[-n, ] <- as.matrix(phi_r_batch)

    # Effective resistance = voltage drop across each pair
    phi_batch[cbind(v[idx, 1], seq_along(idx))] -
      phi_batch[cbind(v[idx, 2], seq_along(idx))]
  })

  unlist(r_list, use.names = FALSE)
}

#' Calculate pairwise effective resistances across a resistance raster.
#'
#' @param resistance_map  Single-layer \code{SpatRaster} of resistance values.
#' @param connections     Two-column data frame / matrix of cell-ID pairs
#'                        (source, target) for which resistance is requested.
#' @param directions      Connectivity rule passed to \code{.graph_from_raster}.
#' @param batch.size      Pairs solved per batch inside
#'                        \code{compute_resistance_matrix}.
#'
#' @return Data frame with columns \code{from}, \code{to}, \code{resistance}.
calc_effective_resistance <- function(resistance_map,
                                      connections,
                                      directions = c("rook", "queen"),
                                      batch_size = 100) {
  g <- .graph_from_raster(resistance_map, directions)
  g <- largest_component(g) # keep only the largest component
  cholesky_laplacian <- .graph_to_laplacian(g)

  # Map cell IDs in `connections` to vertex indices in `g`
  v1 <- match(connections[, 1], V(g)$cid)
  v2 <- match(connections[, 2], V(g)$cid)
  v <- cbind(v1, v2)
  v <- v[complete.cases(v), , drop = FALSE]

  if (nrow(v) == 0) {
    stop("No valid point pairs found within the graph components.")
  }

  resistance <- compute_resistance_matrix(cholesky_laplacian, v, batch_size)

  data.frame(
    from       = V(g)$cid[v[, 1]],
    to         = V(g)$cid[v[, 2]],
    resistance = abs(resistance)
  )
}

#' Calculate pairwise effective resistances across a resistance raster.
#'
#' @param candidates    vector of numeric indices related to candidate nodes
#' @param focal_points  vector/single numeric related to focal point(s)
#' @param n     Connectivity rule passed to \code{.graph_from_raster}.
#'
#' @return Data frame with columns \code{from} \code{to}.
build_connections <- function(candidates, focal_points) {
  stopifnot(is.numeric(focal_points))
  stopifnot(is.numeric(candidates))

  # create dataframe with valid connections between candidates and focal nodes
  candidates <- candidates[!candidates %in% focal_points]
  connections <- expand.grid(from = focal_points, to = candidates)

  # add connections between focal points, if more than one is provided
  if (length(focal_points) > 1) {
    f_conn <- as.data.frame(t(combn(focal_points, 2)))
    names(f_conn) <- c("from", "to")
    connections <- rbind(f_conn, connections)
  }
  connections
}
