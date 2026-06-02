#' Convert a cost distance raster to a polygon within a cost threshold
#'
#' Cells at or below threshold are assigned id, converted to polygons,
#' and returned as a SpatVector. Accepts a file path or SpatRaster.
#'
#' @param x File path (character) or SpatRaster of cost distances
#' @param threshold Maximum cost distance to include
#' @param id Value assigned to cells within threshold (default 1)
#' @param field If provided, used as the polygon attribute name for id
#' @return SpatVector of polygons within the cost threshold
threshold_cost_distance <- function(x, threshold, id = NULL, field = NULL) {
  .val <- 1
  .keep <- FALSE

  if (is.character(x)) {
    r <- terra::rast(x)
  } else if (inherits(x, "SpatRaster")) {
    r <- x
  } else {
    stop(sprintf("%s is not a valid input type.", class(x)))
  }

  if (!is.null(id)) .val <- id
  if (!is.null(field)) {
    .keep <- TRUE
    names(r) <- field
  }

  r <- terra::ifel(r <= threshold, .val, NA)
  terra::as.polygons(r, na.rm = TRUE, values = .keep)
}

#' Load and threshold cost distance rasters into a single SpatVector
#'
#' For each node, loads the cost distance raster, applies the threshold,
#' and returns all polygons row-bound into one SpatVector.
#'
#' @param x Integer node IDs, or character vector of file paths
#' @param threshold Maximum cost distance to include
#' @param dir Directory with node_<id>.tif files (required if x is numeric)
#' @return SpatVector of all thresholded polygons with an id attribute
load_cost_distance_polygons <- function(x, threshold, dir) {
  if (inherits(x, "SpatVector")) {
    x <- seq_along(x)
  }
  if (is.numeric(x) && !missing(dir)) {
    fn <- file.path(dir, paste0("node_", x, ".tif"))
  } else {
    fn <- x
  }

  polygons <- lapply(seq_along(fn), function(i) {
    threshold_cost_distance(fn[i], threshold, id = x[i], field = "id")
  })

  do.call(rbind, polygons)
}
