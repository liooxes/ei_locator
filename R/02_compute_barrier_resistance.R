compute_barrier_resistance <- function(x, roads, railways, others,
                                       resistance = 100) {
  if (length(resistance) < 2) {
    resistance <- rep(resistance, 3)
  }
  out <- rast(ext(x), nlyrs = 1, vals = 0, resolution = 1, 
              crs = "epsg:2056")
  if(!missing(roads)){
    roads$resistance <- resistance[1]
    out <- out + rasterize(roads, out, touches = TRUE,
                           field = "resistance", background = 0, fun = max)
  }
  if(!missing(railways)){
    railways$resistance <- resistance[2]
    out <- out + rasterize(railways, out, touches = TRUE,
                           field = "resistance", background = 0, fun = max)
  }
  if(!missing(others)){
    others$resistance <- resistance[3]
    out <- out + rasterize(others, out, touches = TRUE,
                           field = "resistance", background = 0, fun = max)
  }
  clamp(out, upper = max(resistance))
}
