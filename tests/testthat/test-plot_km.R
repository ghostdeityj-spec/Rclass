test_that("a single curve is drawn when group is NULL", {
  p <- quiet(plot_km(load_project()))
  expect_s3_class(p, "ggplot")
})

test_that("curves by group include the log-rank p-value", {
  p <- quiet(plot_km(load_project(), group = "stage_group",
                     title = "BLCA by stage"))

  expect_s3_class(p, "ggplot")
  expect_equal(p$labels$title, "BLCA by stage")
  labels <- unlist(lapply(p$layers, function(l) l$aes_params$label))
  expect_true(any(grepl("^Log-rank p", labels)))
})

test_that("rows with missing values are dropped with a message", {
  msgs <- testthat::capture_messages(
    plot_km(load_project(), group = "stage_group")
  )
  expect_true(any(grepl("Dropped 7 row", msgs)))
})

test_that("options can be switched off", {
  p <- quiet(plot_km(load_project(), group = "sex", conf_int = FALSE,
                     risk_table = FALSE, pvalue = FALSE))
  labels <- unlist(lapply(p$layers, function(l) l$aes_params$label))

  expect_s3_class(p, "ggplot")
  expect_false(any(grepl("Log-rank", labels)))
})

test_that("a missing column is an error", {
  expect_error(plot_km(load_project(), group = "xx"), "not found")
})

test_that("a palette with too few colours is an error", {
  expect_error(
    quiet(plot_km(load_project(), group = "stage_group", palette = "red")),
    "palette has 1 colours"
  )
})
