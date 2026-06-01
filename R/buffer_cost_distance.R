buffer_cost_distance <- function (v, r, dist) {
  stopifnot(inherits(v, "SpatVector"))
  stopifnot(nrow(v) == 1)
  stopifnot(inherits(r, "SpatRaster"))
  stopifnot(is.numeric(dist))
  stopifnot(dist > 0)
  
  roi <- v |> buffer(dist) |> ext()
  cost_map <- crop(r, roi)
  
  xy <- crds(v)
  target <- cellFromXY(cost_map, xy)

  cost_map[target] <- 0
    
  cost_distance <- costDist(cost_map)
  
  buffer <- cost_distance <= dist
  buffer <- subst(buffer, 0, NA)
  
  buffer <- as.polygons(buffer, values = F)
  
  return (buffer)
}

.costbuffer_focal_pts <- function (v, r, dist) {
  costbuffers <- lapply(seq_len(nrow(v)), function (x){
    pt <- v[x,]
    buffer <- buffer_cost_distance(pt, r, dist)
    buffer$id <- x
    buffer
  })
  costbuffers <- do.call(rbind, costbuffers)
  costbuffers
}

intersect_cost_distance <- function(v, r, dist) {
  buffers <- .costbuffer_focal_pts(v, r , dist)

  pairs <- terra::relate(buffers, relation = "intersects", pairs = T)
  pairs <- pairs[!pairs[,1] == pairs[,2],]
  pairs <- pairs[pairs[,1] < pairs[,2],]
  print(pairs)
  
  intersections <- apply(pairs, 1, function(x) {
    i <- terra::intersect(buffers[x[1],], buffers[x[2],])
    i$id_1 <- x[1]
    i$id_2 <- x[2]
    i
  }) 
  
  intersections <- do.call(rbind, intersections)
  
  return (intersections)
}
