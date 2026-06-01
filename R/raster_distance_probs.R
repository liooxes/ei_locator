library(terra)

# ---- helper: create distance raster ----
.make_distance_raster <- function(x, y) {
  # distance from each raster cell to nearest point
  d <- distance(y, x)
  return(d)
}

# ---- helper: compute ring boundaries ----
.make_rings <- function(distance, n) {
  inner <- seq(0, by = distance, length.out = n)
  outer <- seq(distance, by = distance, length.out = n)
  data.frame(inner = inner, outer = outer)
}

# ---- helper: probability decay across rings ----
.ring_prob_max <- function(n) {
  # linear decay (can be swapped for exponential etc.)
  seq(1, length.out = n, by = -1/(n))
}

# ---- helper: probability decay across rings ----
.ring_prob_min <- function(n, init = 0.8) {
  # linear decay (can be swapped for exponential etc.)
  seq(init, length.out = n, by = -init/(n))
}

# ---- helper: compute probability for one ring ----
.compute_ring_prob <- function(d, inner, outer, p_max, p_min = 0) {
  # mask for ring
  r <- d >= inner & d < outer
  
  # normalize distance within ring (0 inner -> 1 outer)
  norm <- (d - inner) / (outer - inner)
  
  # probability increases outward
  prob <- p_min + norm * (p_max-p_min)
  
  # apply mask
  prob[!r] <- 0
  return(prob)
}

# ---- helper: distance probabilities ----
.buffer_probability <- function(x, y, distance, n) {
  stopifnot(nrow(x) == 1)
  
  # distance raster
  d <- .make_distance_raster(x, y)
  
  # ring definitions
  rings <- .make_rings(distance, n)
  p_max <- .ring_prob_max(n)
  p_min <- .ring_prob_min(n, 0.6)
  
  # initialize output
  out <- rast(y)
  values(out) <- NA
  
  r_list <- lapply(seq_len(n), function(i) {
    .compute_ring_prob(
      d,
      rings$inner[i],
      rings$outer[i],
      p_max[i],
      p_min[i]
    )
  })
  
  rds <- sds(r_list)
  out <- app(rds, "sum")
  return (out)
}

compute_buffered_probabilities <- function(x, y, distance = 100, n = 2) {
  if (!inherits(x, "SpatVector")) stop("x must be SpatVector")
  if (!inherits(y, "SpatRaster")) stop("y must be SpatRaster")
  
  r_list <- lapply(seq_len(nrow(x)), function(i) {
    .buffer_probability(x[i,], y, distance, n)
  })
  
  rds <- sds(r_list)
  
  rsum <- app(rds, "sum")
  
  rcount <- app(rds, function(x) {ifelse(x>0, 1, 0)})
  rcount <- app(rcount, "sum")
  rmask <- ifel(rcount<2, NA, 1)
  
  rout <- mask(rsum, rmask, updatevalue = 0)
  
  rout <- c(rsum, rcount, rout)
  names(rout) <- c("sum", "overlap_count", "masked_sum")
  
  return (rout)
}

