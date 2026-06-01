library(terra)

create_resistance_surface <- function(dim, res) {
  if (inherits(dim, "SpatExtent")){
    r <- terra::rast(dim, resolution = res)
  } else if (is.numeric(dim)) {
    if (length(dim) < 2) {
      ncol <- dim
      nrow <- dim
    } else if (length(dim) < 3) {
      ncol <- dim[1]
      nrow <- dim[2]
    }
    else {
      stop("Length of dim must be either 1 or 2")
    }
    r <- terra::rast(xmin = 0,
                     ymin = 0,
                     xmax = ncol,
                     ymax = nrow,
                     resolution = res)
  } else {
    stop("dim must be either numeric or a SpatExtent")
  }
  values(r) <- 1
  return (r)
}
