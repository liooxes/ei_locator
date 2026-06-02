#' Build a pairwise cost distance matrix from node rasters
#'
#' For each node i, extracts cost distances to all forward nodes (i+1..n),
#' filters to the range (0, dist], and returns a long-format data frame.
#'
#' @param x SpatVector of node points
#' @param dir Directory containing node_<i>.tif cost distance rasters
#' @param dist Maximum cost distance threshold
#' @return Data frame with columns id_1, id_2, costdist
.build_distance_matrix <- function(x, dir, dist) {
  results <- lapply(1:(nrow(x) - 1), function(i) {
    fn <- file.path(dir, paste0("node_", i, ".tif"))
    cd <- terra::rast(fn)

    # Extract cost distances to all forward nodes and name consistently
    m <- terra::extract(cd, x[(i + 1):nrow(x), ], ID = FALSE) |>
      setNames("costdist")
    m <- cbind(id_2 = (i + 1):nrow(x), costdist = m) |> na.omit()

    # Drop origin-coincident (0) and out-of-range cells
    m <- m[m$costdist > 0 & m$costdist <= dist, ]
    if (nrow(m) < 1) {
      return(NULL)
    }

    data.frame(id_1 = i, m)
  })

  do.call(rbind, Filter(Negate(is.null), results))
}

#' Connect point pairs with straight lines
#'
#' @param pts SpatVector of points
#' @param m Two-column integer matrix of index pairs (id_1, id_2).
#'   If omitted, all pairwise combinations are used.
#' @return SpatVector of lines, one per pair
point_pairs_as_lines <- function(pts, m) {
  stopifnot(inherits(pts, "SpatVector"))
  stopifnot(terra::geomtype(pts) == "points")

  if (missing(m)) {
    m <- combn(seq_len(nrow(pts)), m = 2) |> t()
  }

  xy <- terra::crds(pts)

  # Reorder columns from (x1,y1,x2,y2) to (x1,x2,y1,y2)
  # as required by terra::as.lines
  l <- cbind(xy[m[, 1], ], xy[m[, 2], ])[, c(1, 3, 2, 4)]
  terra::as.lines(l, crs = terra::crs(pts))
}

#' Build a spatial line network weighted by cost distance
#'
#' Computes pairwise cost distances, filters by threshold, and returns
#' a SpatVector of lines with costdist as an attribute.
#'
#' @param x SpatVector of node points
#' @param dir Directory containing node_<i>.tif cost distance rasters
#' @param dist Maximum cost distance threshold
#' @return SpatVector of lines with a costdist attribute
build_cost_distance_network <- function(x, dist, dir) {
  dm <- .build_distance_matrix(x, dir, dist)
  l <- point_pairs_as_lines(x, dm[, 1:2])
  values(l) <- dm
  l
}

# — Polygon intersection helpers —————————————————————————————————————————————

#' Intersect two SpatVectors, returning NULL if they do not overlap
#'
#' @param x,y SpatVector polygons
#' @return Intersected SpatVector, or NULL
.intersect_polygons <- function(x, y) {
  if (!terra::is.related(x, y, "intersects")) {
    return(NULL)
  }
  terra::intersect(x, y)
}

#' Intersect one polygon against all eligible forward candidates
#'
#' Candidates are forward nodes (i+1..n) that do not contain the source point,
#' avoiding self-intersections at the origin location.
#'
#' @param i Index of the source polygon
#' @param points SpatVector of node points (parallel to polygons)
#' @param polygons SpatVector of cost distance polygons
#' @return SpatVector of intersections, or NULL
.intersect_one_step <- function(i, points, polygons) {
  stopifnot(nrow(points) == nrow(polygons))

  forward_idx <- (i + 1):nrow(points)
  candidates <- polygons[forward_idx]

  # Exclude candidates whose polygon already contains the source point
  not_at_source <- !terra::is.related(points[i], candidates, "intersects")
  candidates <- candidates[not_at_source]

  .intersect_polygons(polygons[i], candidates)
}

#' Find all pairwise intersections between cost distance polygons
#'
#' Iterates over all nodes, intersecting each polygon against forward
#' candidates to avoid duplicate pairs.
#'
#' @param points SpatVector of node points (parallel to polygons)
#' @param polygons SpatVector of cost distance polygons
#' @return SpatVector of all pairwise intersection areas
intersect_cost_polygons <- function(points, polygons) {
  results <- lapply(1:(nrow(points) - 1), .intersect_one_step,
    points = points,
    polygons = polygons
  )

  do.call(rbind, Filter(Negate(is.null), results))
}
