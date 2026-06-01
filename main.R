# load libraries
library(terra)
library(igraph)

# load source files
source("R/11_cost_distance.R")
source("R/12_cost_polygon.R")
source("R/13_get_aoi.R")
source("R/snap_ext.R")
source("R/point_pairs_as_lines.R")
source("R/get_intersections.R")
source("R/compute_additional_edge_metrics.R")
source("R/calc_effective_resistance.R")
source("R/buffer_cost_distance.R")
source("R/graph_metrics.R")
# load data
v <- terra::vect("data/focals/waterbodies.gpkg", layer = "waterbodies_all")
names(v) <- "id"
resistance <- terra::rast("data/resistance/total.tif")

# define extent
e <- vect("data/raw/bounds_windisch.gpkg") |> snap_ext(5, "corner")

# define output raster
target_resolution <- 2
r <- rast(e, res = target_resolution, crs = crs("epsg:2056"))

# define other params
dist <- 800

# set viewport
par(mfrow = c(1, 2))

# overwrite all data
overwrite_all <- FALSE

# ------------------------------------------------------------------------------
# compute cost distances
# ------------------------------------------------------------------------------
if (overwrite_all) {
  create_cost_distances(v, resistance, dist, "data/cost_distance",
    overwrite = TRUE
  )
}

cost_distance_polygons <- load_cost_distance_polygons(
  v,
  dist,
  "data/cost_distance/"
)

intersection_areas <- intersect_cost_polygons(v, cost_distance_polygons)

if (overwrite_all) {
  writeVector(intersection_areas, "data/tmp.shp", overwrite = TRUE)
}

edges <- build_cost_distance_network(v, dist, "data/cost_distance")

plot(v, ext = r)
plot(edges, "costdist", add = TRUE)

if (overwrite_all) {
  writeVector(edges, "data/focals/graph_edges.gpkg", overwrite = TRUE)
}

# ------------------------------------------------------------------------------
# quantify graph
# ------------------------------------------------------------------------------
g <- edges[, 1:2] |>
  values() |>
  as.matrix() |>
  graph_from_edgelist(directed = FALSE)

E(g)$weight <- edges$costdist

# extract candidate edges
candidate_edges <- as.data.frame(intersection_areas)[, 1:2] |> as.matrix()

if (overwrite_all) {
  point_pairs_as_lines(v, candidate_edges) |>
    writeVector("data/focals/graph_edges.gpkg",
      layer = "candidate_edges",
      insert = TRUE,
      overwrite = TRUE
    )
}

intersection_areas$dicomponents <- candidate_component_index(g, candidate_edges)

plot(v, ext = r)
plot(intersection_areas, "dicomponents", add = TRUE)

candidates <- rasterize(intersection_areas, r,
  "dicomponents", max,
  touches = FALSE
) |>
  as.points(values = TRUE)

candidates$id <- cellFromXY(r, crds(candidates))

sprintf(
  paste0("Provided resistance surface and distance threshold %d",
         "at a spatial resolution of %d m yields %d candidate nodes."),
  dist, target_resolution, nrow(candidates)
)


distances <- candidate_cost_distance(candidates, v, "data/cost_distance")

tmp <- additional_edges(candidates, distances)



start <- Sys.time()

mer <- lapply(seq_len(nrow(candidates)), function(i) {
  ce <- cbind(distances[i, ], seq_len(nrow(v)), 30) |> na.omit()
  weight <- ce[, 1]
  edges <- c(t(ce[, 2:3]))
  cg <- add_vertices(g, 1)
  cg <- add_edges(cg, edges, weight = weight)
  mean(components_pairwise_mean_effective_resistance(cg))
})
 
mer <- do.call(c, mer)
candidates$mer <- mer

helper <- data.frame(config = unique(candidates$dicomponents))
borders <- sapply(helper$config, function(config) {
  min_val <- mer[candidates$dicomponents == config] |> min()
  max_val <- mer[candidates$dicomponents == config] |> max()
  return(c(min_val, max_val))
})
borders <- t(borders) |> as.data.frame()
names(borders) <- c("min", "max")
helper <- cbind(helper, borders)


helper <- merge(candidates, helper, by.x = "dicomponents", by.y = "config", all.x = T)
helper$cdmer <- (helper$max - helper$mer) / (helper$max - helper$min)

rmer <- rasterize(helper, r, "cdmer", background = 0)

print(Sys.time() - start)

writeRaster(rmer, "data/output/cd_mean_eff_res.tif", overwrite = T)

plot(rmer)

# ------------------------------------------------------------------------------
# compute intersections where 1 vertice is missing
# ------------------------------------------------------------------------------

start <- Sys.time()
step <- Sys.time()

results <- lapply(seq_len(nrow(v)), function(foi) {
  # intersection areas of interest
  tmp.area <- aoi[aoi$id_1 == foi | aoi$id_2 == foi]
  if (nrow(tmp.area) < 1) {
    cat("Step: ", foi, "/", nrow(v), "\n", sep = "")
    cat("No areas of interest!\n")
    cat("----------------\n")
    return(NULL)
  }
  tmp.candidates <- candidates[is.related(candidates, tmp.area, "intersects")]
  if (nrow(tmp.candidates) < 1) {
    cat("Step: ", foi, "/", nrow(v), "\n", sep = "")
    cat("No candidate nodes!\n")
    cat("----------------\n")
    return(NULL)
  }

  tmp.crds <- crds(tmp.candidates, df = T)

  eoi <- rbind(buffer(v[foi, ], 50), buffer(tmp.candidates, 50)) |> ext()
  roi <- crop(resistance, eoi)

  tmp.crds$rcell <- cellFromXY(roi, tmp.crds)
  tmp.crds$id <- tmp.candidates$id

  focal_cell <- cellFromXY(roi, v[foi, ] |> crds())

  conn <- .build_connections(tmp.crds$rcell, focal_cell)
  out <- calc_effective_resistance(roi, conn, directions = "rook", batch.size = 50)
  out2 <- merge(tmp.crds, out[, 2:3], by.x = "rcell", by.y = "to")
  cat("Step: ", foi, "/", nrow(v), "\n", sep = "")
  cat("Since start:\n")
  print(Sys.time() - start)
  cat("For this step:\n")
  print(Sys.time() - step)
  cat("----------------\n")
  step <- Sys.time()
  merge(values(candidates), out2[, 4:5], by = "id", all.x = T)[, 7]
})

resistances <- do.call(cbind, results)

mer2 <- lapply(1:nrow(candidates), function(i) {
  ce <- cbind(resistances[i, ], 1:nrow(v), 30) |> na.omit()
  weight <- ce[, 1]
  edges <- c(t(ce[, 2:3]))
  cg <- add_vertices(g, 1)
  cg <- add_edges(cg, edges, weight = weight)
  mean(components_pairwise_mean_effective_resistance(cg))
})

mer2 <- do.call(c, mer2)
candidates$mer2 <- mer2

helper <- data.frame(config = unique(candidates$dci))
borders <- sapply(helper$config, function(config) {
  min_val <- mer2[candidates$dci == config] |> min()
  max_val <- mer2[candidates$dci == config] |> max()
  return(c(min_val, max_val))
})
borders <- t(borders) |> as.data.frame()
names(borders) <- c("min", "max")
helper <- cbind(helper, borders)


helper <- merge(candidates, helper, by.x = "dci", by.y = "config", all.x = T)
helper$cdmer2 <- (helper$max.y - helper$mer2) / (helper$max.y - helper$min.y)

rmer2 <- rasterize(helper, r, "cdmer2", background = 0)
writeRaster(rmer2, "data/ouput/cd_mean_eff_res_stage2.tif", overwrite = T)

plot(rmer2)


comparison <- helper
comparison$comp <- (comparison$cdmer - 0.9) * 10
rcomp <- rasterize(comparison, r, "comp", background = 0)

plot(rcomp)


results <- results[!sapply(results, is.null)]
final <- sds(results) |> lapp(fun = "sum")
count <- lapply(results, FUN = function(x) {
  x > 0
})
count <- sds(count) |> lapp(fun = "sum")

plot(final)
plot(count)
par(mfrow = c(1, 1))
mean <- final / count
mean <- subst(mean, NA, 0)
plot(mean)

writeRaster(final, "data/ouput/final.tif", overwrite = T)
writeRaster(count, "data/ouput/count.tif", overwrite = T)
writeRaster(mean, "data/ouput/mean.tif", overwrite = T)

base_count <- rasterize(i_cost, r, fun = "count")
base_efficiency <- rasterize(i_cost, r, "efficiency", "sum")
base_score <- mean * (base_efficiency / base_count)
plot(base_score)
