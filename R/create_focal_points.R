library(terra)

create_focal_points <- function(r, n = 10) {
  if (inherits(r, "SpatExtent")) {
    r <- terra::rast(r, resolution = 1)
    values(r) <- NA
  }
  
  v <- terra::spatSample(r, n,
                         values = FALSE,
                         as.points = TRUE)
  return(v)
}
