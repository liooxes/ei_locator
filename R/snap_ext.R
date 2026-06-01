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

library(terra)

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
