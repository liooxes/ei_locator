library(testthat)
source("../R/get_distance_pairs.R")

m <- matrix(c(1,2,3,1,1,2), ncol = 2)
v <- terra::vect(m, type="points")
terra::crs(v) <- "+proj=lcc +lat_1=48 +lat_2=33 +lon_0=-100 +ellps=WGS84"

test_that("SpatVector of point type is a valid input", {
  expect_no_error(get_distance_pairs(v,10))
})

test_that("SpatVector of polygon type is a valid input", {
  expect_no_error(get_distance_pairs(terra::buffer(v, 0.1), 10))
})

test_that("Correct distance output", {
  expect_equal(get_distance_pairs(v, 0.6)[,"distance"], c(1,2.2,1.4), tolerance = 0.1)
})

test_that("Correct distance factor", {
  expect_equal(get_distance_pairs(v,0.6)[,"factor"], c(1,3,2))
})