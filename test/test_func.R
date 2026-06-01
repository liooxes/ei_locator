library(testthat)

test_that("add_2 adds 2 to a integer number", {
  expect_equal(add_2(2), 4)
})

test_that("add_2 adds 2 to a float number", {
  expect_equal(add_2(2.3), 4.3)
})

test_that("add_2 rejects string input", {
  expect_error(add_2("hello"))
})