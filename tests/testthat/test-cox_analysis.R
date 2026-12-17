# ---- subgroup_cox() ---------------------------------------------------------

test_that("subgroup_cox gives one overall row and one row per level", {
  r <- quiet(subgroup_cox(load_project(), "stage_2grp",
                          subgroups = c("sex", "age")))

  expect_equal(r$variable, c("Overall", "sex", "sex", "age", "age"))
  expect_equal(r$level, c("All patients", "Female", "Male", "<65", ">=65"))
  expect_equal(r$n[1], sum(r$n[2:3]))
  expect_true(all(r$lower < r$hr & r$hr < r$upper))
  expect_false(is.na(r$p_interaction[2]))
  expect_true(is.na(r$p_interaction[3]))
})

test_that("the overall hazard ratio matches a direct Cox model", {
  x <- load_project()
  r <- quiet(subgroup_cox(x, "stage_2grp", subgroups = "sex"))
  fit <- survival::coxph(survival::Surv(os_months, os_event) ~ stage_2grp,
                         data = x)

  expect_equal(r$hr[1], unname(exp(stats::coef(fit))), tolerance = 1e-8)
})

test_that("age_cutoff changes the age split", {
  r <- quiet(subgroup_cox(load_project(), "stage_2grp", subgroups = "age",
                          age_cutoff = 70))
  expect_equal(r$level[-1], c("<70", ">=70"))
})

test_that("a subgroup without events in one exposure group gives NA", {
  x <- load_project()
  x <- x[!is.na(x$stage_2grp) & !is.na(x$os_event), ]
  x$fake <- "B"
  censored_late <- which(x$stage_2grp == "III-IV" & x$os_event == 0)[1:5]
  early <- which(x$stage_2grp == "I-II")[1:10]
  x$fake[c(censored_late, early)] <- "A"

  r <- quiet(subgroup_cox(x, "stage_2grp", subgroups = "fake"))
  expect_true(is.na(r$hr[r$level == "A"]))
})

test_that("an exposure without exactly two levels is an error", {
  expect_error(quiet(subgroup_cox(load_project(), "stage_group")),
               "exactly 2 levels")
})

test_that("an unknown subgroup column is an error", {
  expect_error(quiet(subgroup_cox(load_project(), "stage_2grp",
                                  subgroups = "xx")),
               "Subgroup column")
})

# ---- sensitivity_cox() ------------------------------------------------------

test_that("sensitivity_cox reports four analyses", {
  r <- sensitivity_cox(load_project(), "stage_2grp")

  expect_equal(nrow(r), 4)
  expect_match(r$analysis[1], "All patients, unadjusted")
  expect_match(r$analysis[4], "Excluding follow-up < 30 days, adjusted")
  expect_true(r$n[3] < r$n[1])
  expect_true(all(r$lower < r$hr & r$hr < r$upper))
})

test_that("min_followup_days changes the exclusion", {
  r <- sensitivity_cox(load_project(), "stage_2grp", min_followup_days = 90)
  expect_match(r$analysis[3], "< 90 days")
})

test_that("an unknown column is an error", {
  expect_error(sensitivity_cox(load_project(), "stage_2grp",
                               covariates = "xx"),
               "not found")
})
