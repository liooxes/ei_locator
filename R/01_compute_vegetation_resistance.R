quickcompute_habitat_resistance <- function(x, ext, ...){
  if(is.character(x)){
    x <- rast(x)
  }
  r <- crop(x, ext)
  compute_habitat_resistance(r, ...)
}

compute_habitat_resistance <- function(x, w = 21,
                                       class_height, class_sd,
                                       class_habitat){
  if (missing(class_height)){
    # classify vegetation heights
    class_height <- c(-Inf, 1.2, 1,
           1.2, 3, 2,
           3, 5, 3,
           5, 10, 4,
           10, Inf, 5) |>
      matrix(ncol=3, byrow=TRUE)
    
  } else {
    stopifnot(inherits(class_height, "matrix"))
    stopifnot(ncol(class_height) == 3)
  }
  x_height_class <- x |> classify(class_height)
  
  x_sd <- x |> focal(w=w,fun='sd')
  if (missing(class_sd)){
    # classify vegetation heights
    class_sd <- c(-Inf, 0.1, 1,
                  .1, .5, 2,
                  .5, 1, 3,
                  1, 3, 4,
                  3, Inf, 5) |>
      matrix(ncol=3, byrow=TRUE)
  } else {
    stopifnot(inherits(class_sd, "matrix"))
    stopifnot(ncol(class_sd) == 3)
  }
  
  x_sd_class <- classify(x_sd, class_sd)
  
  habitat <- 10*x_sd_class + x_height_class
  if (missing(class_habitat)){
    # classify vegetation heights
    class_habitat <- c(0, 14, 2,
                  14, 20, 1.75,
                  20, 23, 2,
                  23, 30, 1.75,
                  30, 33, 2,
                  33, 40, 1.5,
                  40, 43, 1.75,
                  43, 50, 1.25,
                  50, Inf, 1) |>
      matrix(ncol=3, byrow=TRUE)
  } else {
    stopifnot(inherits(class_habitat, "matrix"))
    stopifnot(ncol(class_habitat) == 3)
  }
  habitat_class <- habitat |> classify(class_habitat)
  
  habitat_class <- resample(habitat_class,
                            rast(e, res = 1, crs = crs(habitat_class)))
  
  habitat_class
}
