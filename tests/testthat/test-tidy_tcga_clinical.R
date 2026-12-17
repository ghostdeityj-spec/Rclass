out_cols <- c("patient_id", "project", "age", "sex", "race", "ethnicity",
              "stage", "stage_group", "tnm", "tumor_status", "os_days",
              "os_months", "os_event", "os_note")

# ---- Normal cases -----------------------------------------------------------

test_that("the example file is read into one row per patient", {
  x <- quiet(tidy_tcga_clinical(example_file()))

  expect_s3_class(x, "data.frame")
  expect_equal(nrow(x), 949)
  expect_named(x, out_cols)
  expect_setequal(unique(x$project), c("BLCA_TCGA", "KIRC_TCGA"))
})

test_that("project keeps only the requested cancer", {
  x <- load_project("KIRC_TCGA")

  expect_equal(nrow(x), 537)
  expect_true(all(x$project == "KIRC_TCGA"))
})

test_that("overall survival uses death or last follow-up", {
  f <- write_clinical(data.frame(
    vital_status = c("Dead", "Alive"),
    days_to_death = c(300, NA),
    days_to_last_followup = c(NA, 600)
  ))
  x <- quiet(tidy_tcga_clinical(f))

  expect_equal(x$os_days, c(300, 600))
  expect_equal(x$os_event, c(1L, 0L))
  expect_equal(x$os_months, c(300, 600) / 30.4375)
  expect_true(all(is.na(x$os_note)))
})

test_that("age, sex, stage and tumour status are recoded", {
  f <- write_clinical(data.frame(
    vital_status = "Alive", days_to_death = NA,
    days_to_last_followup = 100, days_to_birth = -365.25 * 70,
    gender = "FEMALE", stage_event_pathologic_stage = "Stage IIIB",
    person_neoplasm_cancer_status = "WITH TUMOR"
  ))
  x <- quiet(tidy_tcga_clinical(f))

  expect_equal(x$age, 70)
  expect_equal(as.character(x$sex), "Female")
  expect_equal(as.character(x$stage_group), "III")
  expect_equal(levels(x$stage_group), c("I", "II", "III", "IV"))
  expect_equal(as.character(x$tumor_status), "With tumor")
})

# ---- Edge cases -------------------------------------------------------------

test_that("unusable survival data become NA with a reason", {
  f <- write_clinical(data.frame(
    vital_status = c(NA, "Dead", "Alive", "Alive"),
    days_to_death = c(NA, NA, NA, NA),
    days_to_last_followup = c(100, 100, NA, -5)
  ))
  msgs <- testthat::capture_messages(x <- tidy_tcga_clinical(f))

  expect_true(all(is.na(x$os_days)))
  expect_true(all(is.na(x$os_event)))
  expect_equal(x$os_note, c("missing vital status",
                            "dead without days_to_death",
                            "alive without days_to_last_followup",
                            "negative survival time"))
  expect_true(any(grepl("set to NA for 4 patient", msgs)))
})

test_that("stages outside I to IV give NA in stage_group", {
  f <- write_clinical(data.frame(
    vital_status = "Alive", days_to_death = NA, days_to_last_followup = 10,
    stage_event_pathologic_stage = c("Stage 0", "IS", "I/II NOS", "Stage X",
                                     "Stage IVA")
  ))
  x <- quiet(tidy_tcga_clinical(f))

  expect_equal(as.character(x$stage_group), c(NA, NA, NA, NA, "IV"))
})

# ---- Wrong input ------------------------------------------------------------

test_that("a missing file is an error", {
  expect_error(tidy_tcga_clinical("no_such_file.txt"), "File not found")
})

test_that("an unknown project is an error", {
  expect_error(tidy_tcga_clinical(example_file(), project = "XXX_TCGA"),
               "Unknown project")
})

test_that("a file without the needed columns is an error", {
  path <- tempfile(fileext = ".txt")
  utils::write.table(data.frame(a = 1, b = 2), path, sep = "\t",
                     row.names = FALSE)

  expect_error(tidy_tcga_clinical(path), "missing these columns")
})
