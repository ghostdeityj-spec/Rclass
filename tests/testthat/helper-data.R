# Path of the example data shipped with the package.
example_file <- function() {
  system.file("extdata", "tcga_blca_kirc_clinical.txt", package = "Rclass")
}

quiet <- function(expr) suppressMessages(expr)

# Tidy data for one project, with a two-level stage exposure.
load_project <- function(project = "BLCA_TCGA") {
  x <- quiet(tidy_tcga_clinical(example_file(), project = project))
  x$stage_2grp <- factor(
    ifelse(x$stage_group %in% c("III", "IV"), "III-IV",
           ifelse(x$stage_group %in% c("I", "II"), "I-II", NA)),
    levels = c("I-II", "III-IV")
  )
  x
}

# Write a small clinical file in the TCGA format to a temporary file.
write_clinical <- function(rows) {
  base <- data.frame(
    bcr_patient_barcode = paste0("P", seq_len(nrow(rows))),
    Project_ID = "TEST_TCGA",
    gender = "MALE", race_list = "WHITE", ethnicity = NA,
    stage_event_pathologic_stage = "Stage II",
    stage_event_tnm_categories = "T2N0M0",
    person_neoplasm_cancer_status = "TUMOR FREE",
    days_to_birth = -25000,
    stringsAsFactors = FALSE
  )
  for (nm in names(rows)) base[[nm]] <- rows[[nm]]
  path <- tempfile(fileext = ".txt")
  utils::write.table(base, path, sep = "\t", quote = FALSE,
                     row.names = FALSE, na = "")
  path
}
