library(testthat)
source("../R/compute_euclidean_overlap.R")

r <- terra::rast()
pts <- terra::spatSample(r, 10, as.points = TRUE)

#test_that("output type is a SpatRaster", {
#  expect_true(inherits(compute_euclidean_overlap(pts, r, 10), "SpatRaster"))
#})

