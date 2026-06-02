library(terra)

#' Connect point pairs with straight lines
#'
#' @param pts SpatVector of points
#' @param m Two-column integer matrix of index pairs (id_1, id_2).
#'   If omitted, all pairwise combinations are used.
#' @return SpatVector of lines, one per pair
point_pairs_as_lines <- function(pts, m = NULL) {
  stopifnot(inherits(pts, "SpatVector"))
  stopifnot(terra::geomtype(pts) == "points")
  
  if (is.null(m)) {
    m <- combn(seq_len(nrow(pts)), m = 2) |> t()
  }
  
  xy <- terra::crds(pts)
  
  # Reorder columns from (x1,y1,x2,y2) to (x1,x2,y1,y2)
  # as required by terra::as.lines
  l <- cbind(xy[m[, 1], ], xy[m[, 2], ])[, c(1, 3, 2, 4)]
  terra::as.lines(l, crs = terra::crs(pts))
}

#' Returns an extent snapped to a target resolution
#'
#' This function takes a SpatVector or SpatRaster and snaps its extents to a
#' target resolution
#'
#' @param x A SpatVector or SpatRaster
#' @param snapping_resolution A numeric value, extents are rounded to a multiple
#' of this value
#' @return A SpatExtent snapped to the target resolution
#' @export
#' @examples
#' v <- vect(data)
#' p <- buffer_dissolve(p, width = 10)
#' @seealso \code{\link{subtract_two_numbers}}, \code{\link[base]{sum}}
#' @keywords math arithmetic
snap_ext <- function(x, snapping_resolution = 1,
                     snap_to = "center") {
  stopifnot(inherits(x,"SpatVector") | inherits(x, "SpatRaster"))
  stopifnot(terra::crs(x, describe = TRUE)$code == 2056)
  stopifnot(is.numeric(snapping_resolution))
  e <- terra::ext(x)
  e_snapped <- terra::ext(
    floor(e$xmin / snapping_resolution) * snapping_resolution,
    ceiling(e$xmax / snapping_resolution) * snapping_resolution,
    floor(e$ymin / snapping_resolution) * snapping_resolution,
    ceiling(e$ymax / snapping_resolution) * snapping_resolution
  )
  if (snap_to == "center") {
    e_snapped <- terra::ext(
      e_snapped$xmin - snapping_resolution / 2,
      e_snapped$xmax + snapping_resolution / 2,
      e_snapped$ymin - snapping_resolution / 2,
      e_snapped$ymax + snapping_resolution / 2
    )
  }
  
  return (e_snapped)
}
