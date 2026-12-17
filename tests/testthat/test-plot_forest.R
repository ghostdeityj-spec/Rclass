test_that("plot_forest draws the subgroup results", {
  r <- quiet(subgroup_cox(load_project(), "stage_2grp",
                          subgroups = c("sex", "age")))
  p <- plot_forest(r, title = "Stage III-IV vs I-II")

  expect_s3_class(p, "ggplot")
  expect_equal(nrow(p$data), nrow(r))
  expect_true(any(grepl("^Overall", levels(p$data$label))))
  expect_true(any(grepl("interaction p", levels(p$data$label))))
})

test_that("rows with NA hazard ratio are listed but not plotted", {
  r <- quiet(subgroup_cox(load_project(), "stage_2grp", subgroups = "sex"))
  r$hr[2] <- NA
  p <- plot_forest(r)

  expect_equal(nrow(p$data), 3)
  expect_equal(nrow(p$layers[[3]]$data), 2)
})

test_that("input that is not from subgroup_cox is an error", {
  expect_error(plot_forest(data.frame(a = 1)), "subgroup_cox")
})
