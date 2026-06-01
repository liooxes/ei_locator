.get_relative_cost_distance <- function(x, y, upper = Inf, lower = -Inf) {
  if(!(upper == Inf & lower == -Inf)){
    m <- x >= lower & x <= upper
    x <- mask(x, m, maskvalue = FALSE)
  }
  x / y
}

.cost_distance_to_euclidean <- function(x){
  m <- x > 0
  x <- mask(x, m, maskvalue = TRUE)
  distance(x)
}

xx <- function(x, upper = Inf, lower = -Inf, threshold = "mean",
               n_classes = 5, min_area = 10) {
  y <- .cost_distance_to_euclidean(x)
  i <- .get_relative_cost_distance(x, y, upper, lower)
  if (!is.numeric(threshold)){
    threshold <- mean(values(i), na.rm = T)
  }
  m <- i <= threshold
  i <- mask(i, m, maskvalue = FALSE)
  
  breaks <- seq(1, max(values(i), na.rm = T), length.out = n_classes + 1)
  class <- cbind(breaks[-(n_classes + 1)], breaks[-1], seq(1,n_classes))
  i <- classify(i, class)
  
  v <- as.polygons(i) |> disagg()
  
  names(v) <- "reachability"
  v$area <- expanse(v)
  
  v <- v[v$area >= min_area,]
  
  return(v)
}
