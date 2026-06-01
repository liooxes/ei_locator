library(testthat)
source("../R/create_focal_points.R")

r <- terra::rast()
e <- terra::ext(0,100,0,100)

test_that("create_focal_points creates a SpatVect of type Point", {
  expect_equal(terra::geomtype(create_focal_points(r)), "points")
})

test_that("focal points are created inside raster", {
  v <- create_focal_points(r, 10)
  n <- terra::crop(v, r) |> nrow()
  expect_equal(n, 10)
})

test_that("focal points are created inside extent", {
  v <- create_focal_points(e, 10)
  n <- terra::crop(v, e) |> nrow()
  expect_equal(n, 10)
})

test_that("n points are created", {
  expect_equal(nrow(create_focal_points(r, 10)), 10)
})