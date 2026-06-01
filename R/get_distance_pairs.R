library(terra)

get_distance_pairs <- function(x, dist) {
  t <- terra::distance(x, pairs = T)
  
  t <- t |>
    cbind(floor(t[,3]/dist))
  colnames(t) <- c("id1", "id2", "distance", "factor")
  
  return(t)
}