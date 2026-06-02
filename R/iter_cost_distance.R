#' Compute cost distance from a point within a spatial limit
#'
#' @param x SpatVector point
#' @param rast SpatRaster friction/cost surface
#' @param limit Buffer radius in map units
#' @param ... Additional arguments passed to terra::costDist
#' @return Cropped SpatRaster of cost distances
.limited_cost_distance <- function(x, rast, limit, ...) {
  e <- terra::buffer(x, limit) |>
    terra::ext()
  r <- terra::crop(rast, e)

  # Warn as zero-value cells may conflict with the origin cell assignment below
  zero_cells <- sum(terra::values(r) == 0, na.rm = TRUE)
  if (zero_cells > 0) {
    warning(sprintf(
      "Cost raster contains %d cell(s) with value 0.",
      zero_cells
    ))
  }

  # Set origin cell to 0 so cost distance radiates outward from x
  i <- terra::cells(r, x, method = "simple")[, 2]
  r[i] <- 0

  terra::costDist(r, ...)
}

#' Compute and write cost distance raster to disk
#'
#' @param x SpatVector point
#' @param rast SpatRaster friction/cost surface
#' @param limit Buffer radius in map units
#' @param filename Output file path (.tif)
#' @param create_dir Create output directory if it doesn't exist
#' @param overwrite Overwrite existing file
#' @return Invisibly, the result of .limited_cost_distance
.write_limited_cost_distance <- function(x, rast, limit,
                                         filename,
                                         create_dir = TRUE,
                                         overwrite = FALSE) {
  if (create_dir) {
    d <- dirname(filename)
    if (!dir.exists(d)) dir.create(d)
  }

  .limited_cost_distance(x, rast, limit,
    filename = filename, overwrite = overwrite
  )
}

#' Compute cost distance rasters for all nodes in a SpatVector
#'
#' Iterates over each row of x, writing one cost distance raster per node
#' to dir/node_<i>.tif.
#'
#' @param x SpatVector with one point per row
#' @param rast SpatRaster friction/cost surface
#' @param limit Buffer radius in map units
#' @param dir Output directory
#' @param ... Additional arguments passed to .write_limited_cost_distance
#' @return List of costDist results (one per node), invisibly
create_cost_distances <- function(x, rast, limit, dir, ...) {
  lapply(seq_along(x), function(i) {
    filename <- file.path(dir, paste0("node_", i, ".tif"))
    .write_limited_cost_distance(
      x = x[i, ], rast = rast, limit = limit,
      filename = filename, ...
    )
  })
}

# ------------------------------------------------------------------------------
# cost distance of candidates to nodes, may replace later!
# ------------------------------------------------------------------------------
candidate_cost_distance <- function(candidates, v, dir) {
  distances <- lapply(seq_len(nrow(v)), function(i) {
    fn <- file.path(dir, paste0("node_", i, ".tif", sep = ""))
    cd <- rast(fn)
    m <- extract(cd, candidates)
    m <- replace(m, m > dist, NA)
    m[, 2]
  })
  
  do.call(cbind, distances)
}

additional_edges <- function(candidates, distances) {
  results <- lapply(seq_len(nrow(candidates)), function(i){
    ce <- cbind(distances[i, ], seq_len(ncol(distances)), ncol(distances)+1) |>
      na.omit()
    
    # refactor to a single output
    list(edges = c(t(ce[, 2:3])), weights = ce[, 1])
  })
  do.call(rbind, results)
}

# ------------------------------------------------------------------------------
# benchmark cost distance algorithm by distance
# ------------------------------------------------------------------------------

benchmark_cost_distance <- function(x, rast, distances) {
  dir <- "data/tmp"
  n <- length(distances)
  time <- lapply(1:n, function(i) {
    limit <- distances[i]
    cat("Progressing distance [", i, "/", n, "]: ", limit, "m \n", sep = "")
    start <- Sys.time()
    create_cost_distances(
      x = x, rast = rast, limit = limit,
      dir = dir, overwrite = TRUE
    )
    Sys.time() - start
  })
  time <- do.call(rbind, time)
  time
}


