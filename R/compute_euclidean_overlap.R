source("../R/get_intersections.R")

compute_euclidean_overlap <- function(v, r,
                                      distance = 100,
                                      steps = 2,
                                      as.raster = FALSE) {
  stopifnot(inherits(v, "SpatVector"))
  
  if (missing(r)) {
    e <- terra::buffer(v, distance) |> terra::ext()
    r <- terra::rast(v, resolution = 1)
  }
  
  pairs <- get_distance_pairs(v, distance)
  
  p <- terra::buffer(v, distance)
  p <- terra::crop(p, r)
  
  targets <- c(0,1)
  
  target_areas <- sapply(targets, function(x) {
    v <- get_intersections(p, pairs[pairs[, "factor"] == x, ,drop = F])
    v$type = x
    v
  })
  
  target_areas <- do.call(rbind, target_areas)
  
  if (as.raster) {
    target_areas <- terra::rasterize(target_areas, r, "type",
                                     fun = "sum",
                                     background = -1)
  }
  
  return (target_areas)
}
