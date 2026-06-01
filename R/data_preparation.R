
knitr::opts_chunk$set(eval = FALSE)

# load libraries
library(terra)

# ------------------------------------------------------------------------------
# compute focal points
# ------------------------------------------------------------------------------
focal_points <- vect("data/focals/waterbodies.gpkg", layer = "waterbodies_all")

# ------------------------------------------------------------------------------
# compute cost raster
# ------------------------------------------------------------------------------
target_extent <- vect("data/raw/bounds_windisch.gpkg") |> ext()
target_raster <- rast(target_extent,
  resolution = 1,
  crs = crs(focal_points)
)

save_steps <- TRUE

# ---- land use resistance -----
# load land use data and mapping
lulc <- vect("data/raw/lulc_av.gpkg")
mapping_field <- "Art"
lulc_mapping <- read.csv("data/raw/lulc_resistance_mapping.csv")

# merge resistanc values to vector dataset
lulc_resistance_v <- merge(lulc[, mapping_field], lulc_mapping,
  by.x = mapping_field, by.y = "code",
  all.x = TRUE
)

# filter and warn fields that could not be matched
unmatched <- lulc[is.na(lulc_res$resistance), mapping_field] |>
  as.data.frame() |>
  unique()

if (nrow(unmatched) > 0) {
  warning(
    "The following LULC codes have no resistance value and will be NA: ",
    paste(unmatched, collapse = ", ")
  )
}

# rasterize vector dataset
lulc_resistance <- rasterize(lulc_resistance_v, target_raster,
  field = "resistance",
  fun = max,
  background = NA,
  touches = TRUE
)

if (save_steps) {
  writeRaster(lulc_resistance, "data/resistance/lulc.tif", overwrite = TRUE)
}

# ---- barrier resistance -----
roads <- vect("data/raw/barriers.gpkg", layer = "performance_road")
railways <- vect("data/raw/barriers.gpkg", layer = "railways")
rivers <- vect("data/raw/barriers.gpkg", layer = "rivers")

roads$resistance <- 100
railways$resistance <- 100
rivers$resistance <- 100

barriers <- rbind(
  roads[, "resistance"],
  railways[, "resistance"],
  rivers[, "resistance"]
)

barrier_resistance <- rasterize(barriers,
  target_raster,
  touches = TRUE,
  field = "resistance",
  background = 0,
  fun = max
)

if (save_steps) {
  writeRaster(lulc_resistance, "data/resistance/barriers.tif", overwrite = TRUE)
}

# ---- vegetation structure resistance -----
# load vegetation height raster
vegetation_height <- rast("data/raw/vegetation_height_all.tif") |>
  crop(target_extent)

# define windowsize, must be uneven
window_size <- 21


mean_mapping <- c(
  -Inf, 1.2, 1,
  1.2, 3, 2,
  3, 5, 3,
  5, 10, 4,
  10, Inf, 5
) |>
  matrix(ncol = 3, byrow = TRUE)

sd_mapping <- c(
  -Inf, 0.1, 1,
  .1, .5, 2,
  .5, 1, 3,
  1, 3, 4,
  3, Inf, 5
) |>
  matrix(ncol = 3, byrow = TRUE)

combined_mapping <- c(
  0, 14, 2,
  14, 20, 1.75,
  20, 23, 2,
  23, 30, 1.75,
  30, 33, 2,
  33, 40, 1.5,
  40, 43, 1.75,
  43, 50, 1.25,
  50, Inf, 1
) |>
  matrix(ncol = 3, byrow = TRUE)

mean_height <- focal(vegetation_height, w = window_size, fun = "mean") |>
  classify(mean_mapping)

sd_height <- focal(vegetation_height, w = window_size, fun = "sd") |>
  classify(sd_mapping)

vegetation_resistance <- (10 * sd_height + mean_height) |>
  classify(combined_mapping)

if (save_steps) {
  writeRaster(vegetation_resistance,
    paste0(
      "data/resistance/vegetation_",
      (window_size - 1) / 2,
      "m.tif"
    ),
    overwrite = TRUE
  )
}

# ---- combine resistance layers -----
resistance_stack <- sds(
  lulc_resistance,
  barrier_resistance,
  vegetation_resistance
)

total_resistance <- app(resistance_stack, max)

writeRaster(total_resistance, "data/resistance/total.tif", overwrite = TRUE)