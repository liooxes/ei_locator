library(testthat)
source("../R/create_resistance_surface.R")

test_that("create_resistance_surface returns raster", {
  expect_true(inherits(create_resistance_surface(10,1), "SpatRaster"))
})

test_that("create_resistance_surface works with numeric(1) input", {
  expect_equal(ncell(create_resistance_surface(100,1)),10000)
})

test_that("create_resistance_surface works with numeric(2) input", {
  expect_equal(ncell(create_resistance_surface(c(100,200),1)),20000)
})

test_that("create_resistance_surface works with SpatExtent input", {
  e <- ext(0, 100, 0, 100)
  expect_equal(ncell(create_resistance_surface(e,1)), 10000)
})

test_that("raster has values", {
  expect_true(hasValues(create_resistance_surface(100,1)))
})

test_that("minimal resistance value is larger than 1", {
  expect_true(global(create_resistance_surface(100,1),"min") >= 1)
})