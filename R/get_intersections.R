library(terra)

# ------------------------------------------------------------------------------
# helper: finds overlapping areas by different buffers
# ------------------------------------------------------------------------------
.find_overlaps <- function(p1, p2, r, max_n) {
  d <- distance(p1, p2)[1,1]
  
  n <- floor(d/r)
  if (n < 1){
    i <- intersect(buffer(p1, r), buffer(p2, r))
    i$dist_1 <- r
    i$dist_2 <- r
    i$priority <- 1/(2*r)
    return(i)
  }
  if (!missing(max_n)) {
    if (n > max_n) {
      return (vect())
    }
  }
  
  bm <- cbind(seq_len(n),rev(seq_len(n)))
  
  intersections <- apply(bm, 1, function(x) {
    i <- intersect(buffer(p1, r*x[1]), buffer(p2, r*x[2]))
    i$dist_1 <- r*x[1]
    i$dist_2 <- r*x[2]
    i$priority <- 1/(i$dist_1 + i$dist_2) + pmax(1/i$dist_1, 1/i$dist_2)
    i
  })
  
  intersections <- intersections[!sapply(intersections, is.null)]
  
  if (length(intersections) == 0) {
    return(vect())
  }
  
  result <- do.call(rbind, intersections)
  
  return(result)
}

# ------------------------------------------------------------------------------
# tbd
# ------------------------------------------------------------------------------
get_intersections <- function(x, distance, max_n, id = "id") {
  
  stopifnot(inherits(x, "SpatVector"))
  if (nrow(x) < 2) {
    return (vect())
  }
  cmb <- combn(seq_len(nrow(x)), 2)
  
  intersections <- apply(cmb, 2, function(x) {
    p1 <- v[x[1],]
    p2 <- v[x[2],]
    i <- .find_overlaps(p1, p2, r = distance, max_n = max_n)
    i$id_1 <- x[1]
    i$id_2 <- x[2]
    i
  })
  
  intersections <- intersections[!sapply(intersections, is.null)]
  
  if (length(intersections) == 0) {
    return(vect())
  }
  
  result <- do.call(rbind, intersections)
  
  return(result)
}



