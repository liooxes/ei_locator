library(terra)
source("R/calc_effective_resistance.R")

# --- 1. Create a uniform resistance raster (EPSG:2056, all values = 2) -------
r <- rast(
  xmin = 2600000, xmax = 2601000,
  ymin = 1200000, ymax = 1201000,
  resolution = 1,
  crs = "EPSG:2056"
)
values(r) <- 2

# --- 2. Define focal point and candidate points -------------------------------
focal_pt <- vect(matrix(c(2600500, 1200500), ncol = 2),
  type = "points", crs = "EPSG:2056"
)

num_candidates <- 200

candidate_pts <- vect(
  cbind(2600500, seq(1200500, 1200600, length.out = num_candidates + 1)),
  type = "points", crs = "EPSG:2056"
)[-1, ]
candidate_pts$id <- seq_len(num_candidates)

plot(focal_pt, add = TRUE, col = "red")
plot(candidate_pts, add = TRUE)

# --- 3. Euclidean distance ----------------------------------------------------
focal_crds <- crds(focal_pt)
cand_crds <- crds(candidate_pts, df = TRUE)

euclidean <- sqrt(
  (cand_crds$x - focal_crds[1, "x"])^2 +
    (cand_crds$y - focal_crds[1, "y"])^2
)

# --- 5. Effective resistance --------------------------------------------------
num_extents <- 5
first_extent <- ext(c(2600400, 2600600, 1200400, 1200600)) |>
  vect(crs = "epsg:2056")

scopes <- seq(0, 200, length.out = num_extents)

extents <- sapply(scopes, function(s) {
  ext(buffer(first_extent, s))
})


results <- lapply(extents, function(e) {
  print(e)
  roi <- crop(r, e)
  cand_crds$rcell <- cellFromXY(roi, cand_crds[, c("x", "y")])
  focal_cell_roi <- cellFromXY(roi, focal_crds)

  conn <- .build_connections(cand_crds$rcell, focal_cell_roi)

  calc_effective_resistance(roi, conn,
    directions = "queen", batch.size = 50
  )[, 3]
})


# --- 6. Compare ---------------------------------------------------------------
comparison <- data.frame(
  euclidean_dist  = c(0, euclidean),
  ext_1           = c(0, results[[1]]),
  ext_2           = c(0, results[[2]]),
  ext_3           = c(0, results[[3]]),
  ext_4           = c(0, results[[4]]),
  ext_5           = c(0, results[[5]])
)

print(comparison)

par(mfrow = c(1, 1))

plot(comparison$euclidean_dist, comparison$ext_1,
  type = "l",
  lwd  = 2,
  col  = "gray1",
  xlab = "Euclidean Distance (m)",
  ylab = "Cost Distance",
  main = "Euclidean vs Cost Distance",
  ylim = c(0, max(comparison$ext_1, na.rm = TRUE))
)

lines(comparison$euclidean_dist, comparison$ext_2, lwd = 2, col = "gray21")

lines(comparison$euclidean_dist, comparison$ext_3, lwd = 2, col = "gray41")

lines(comparison$euclidean_dist, comparison$ext_4, lwd = 2, col = "gray61")

lines(comparison$euclidean_dist, comparison$ext_5, lwd = 2, col = "gray81")

legend("topleft",
  legend = paste("Buffer:", round(scopes), "m"),
  col    = c("gray1", "gray21", "gray41", "gray61", "gray81"),
  lwd    = 2,
  title  = "Extent buffer"
)
