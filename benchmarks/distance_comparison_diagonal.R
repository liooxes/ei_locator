library(terra)
source("R/calc_effective_resistance.R")

# --- 1. Create a uniform resistance raster (EPSG:2056, all values = 2) -------
r <- rast(
  xmin = 2600000, xmax = 2601000,
  ymin = 1200000, ymax = 1201000,
  resolution = 1,
  crs = "EPSG:2056"
)
values(r) <- 1

# --- 2. Define focal point and candidate points -------------------------------
focal_pt <- vect(matrix(c(2600500, 1200500), ncol = 2),
  type = "points", crs = "EPSG:2056"
)

num_candidates <- 100

candidate_pts <- vect(
  cbind(seq(2600500, 2600900, length.out = num_candidates + 1),
        seq(1200500, 1200500, length.out = num_candidates + 1)),
  type = "points", crs = "EPSG:2056"
)[-1, ]
candidate_pts$id <- seq_len(num_candidates)

plot(r)
plot(focal_pt, add = TRUE, col = "red")
plot(candidate_pts, add = TRUE)

# --- 3. Euclidean distance ----------------------------------------------------
focal_crds <- crds(focal_pt)
cand_crds <- crds(candidate_pts, df = TRUE)

euclidean <- sqrt(
  (cand_crds$x - focal_crds[1, "x"])^2 +
    (cand_crds$y - focal_crds[1, "y"])^2
)

# --- 4. Cost distance (accumulated cost on uniform surface) -------------------
# On a uniform surface of value 2, cost distance = euclidean * 2
focal_cell <- cellFromXY(r, focal_crds)
values(r)[focal_cell] <- 0
cost_dist <- costDist(r) # terra::costDist
cost_at_candidates <- extract(cost_dist, candidate_pts)[, 2]

# --- 5. Effective resistance --------------------------------------------------
cand_crds$rcell <- cellFromXY(r, cand_crds[, c("x", "y")])
focal_cell_roi <- cellFromXY(r, focal_crds)

conn <- .build_connections(cand_crds$rcell, focal_cell_roi)

out2 <- calc_effective_resistance(r, conn,
  directions = "queen", batch.size = 50
)

# Adjust column indexing if output structure differs
resistance_vals <- merge(
  cand_crds, out[, 2:3],
  by.x = "rcell", by.y = "to"
)[, ncol(merge(cand_crds, out[, 2:3], by.x = "rcell", by.y = "to"))]

# --- 6. Compare ---------------------------------------------------------------
comparison <- data.frame(
  euclidean_dist = c(0, euclidean),
  cost_dist = c(0, cost_at_candidates),
  resist_dist_queen = c(0, out2[, 3])
)

print(comparison)

par(mfrow = c(1, 2))

plot(comparison$euclidean_dist, comparison$cost_dist,
  type = "l",
  xlab = "Euclidean Distance (m)",
  ylab = "Cost Distance",
  main = "Euclidean vs Cost Distance",
  ylim = c(0, max(comparison$cost_dist, na.rm = TRUE))
)

plot(comparison$euclidean_dist, comparison$resist_dist_queen,
  type = "l",
  xlab = "Euclidean Distance (m)",
  ylab = "Resistance Distance",
  main = "Euclidean vs Resistance Distance",
  ylim = c(0, max(comparison$resist_dist_queen, na.rm = TRUE))
)

# --- 7. Fit function ----------------------------------------------------------
# Fit log model: resistance ~ a * log(euclidean) + b
fit <- nls(resist_dist_queen ~ a * log(euclidean_dist) + b,
           data = comparison[-1, ],          # drop the (0,0) point
           start = list(a = 1, b = 0))

summary(fit)
coef(fit)  # gives you a and b

x_seq <- seq(min(comparison$euclidean_dist[-1]),
             max(comparison$euclidean_dist),
             length.out = 200)

y_pred <- coef(fit)["a"] * log(x_seq) + coef(fit)["b"]

par(mfrow = c(1, 1))

plot(comparison$euclidean_dist, comparison$resist_dist_queen,
     type = "l", lwd = 2,
     xlab = "Euclidean Distance (m)",
     ylab = "Resistance Distance",
     main = "Euclidean vs Resistance Distance",
     ylim = c(0, max(comparison$resist_dist_queen, na.rm = TRUE)))

lines(x_seq, y_pred, col = "red", lwd = 2, lty = 2)

# Add equation to plot
a <- round(coef(fit)["a"], 3)
b <- round(coef(fit)["b"], 3)
legend("topleft",
       legend = paste0("y = ", a, " * ln(x) + ", b),
       col = "red", lty = 2, lwd = 2)