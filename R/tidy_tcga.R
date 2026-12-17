#' Read and tidy the TCGA clinical patient table
#'
#' @description
#' Reads the pan-cancer TCGA clinical patient table (one row per patient,
#' tab-separated) and returns a compact data frame with the variables needed
#' for survival analysis: patient ID, cancer project, age, sex, race,
#' ethnicity, pathologic stage, TNM, tumour status, and overall survival.
#'
#' @param file Path to the tab-separated clinical patient file, for example
#'   `"TCGA_clinical_patient.txt"`.
#' @param project Optional character vector of TCGA projects to keep, using
#'   the values of the `Project_ID` column, for example `"BLCA_TCGA"`. The
#'   default, `NULL`, keeps all projects.
#'
#' @details
#' **Overall survival.** `os_days` is `days_to_death` for patients whose
#' `vital_status` is `"Dead"` and `days_to_last_followup` for patients who
#' are `"Alive"`; `os_event` is 1 for death and 0 for censoring. `os_months`
#' is `os_days / 30.4375`.
#'
#' Patients are kept but their survival time and event are set to `NA` when
#' * `vital_status` is missing;
#' * they are dead but `days_to_death` is missing;
#' * they are alive but `days_to_last_followup` is missing;
#' * the survival time is negative.
#'
#' The reason is stored in `os_note`, and the number of patients for each
#' reason is reported with [message()]. Survival functions drop these
#' patients automatically.
#'
#' **Age** is computed from `days_to_birth` (`-days_to_birth / 365.25`) for
#' every patient, because `age_at_initial_pathologic_diagnosis` contains
#' non-numeric entries for some patients.
#'
#' **Stage.** `stage` keeps the original `stage_event_pathologic_stage`
#' value; `stage_group` collapses it to `"I"`, `"II"`, `"III"` or `"IV"`.
#' Values that do not belong to stages I to IV (`"Stage 0"`, `"IS"`,
#' `"I/II NOS"`, `"Stage X"`) become `NA` in `stage_group`. Pathologic stage
#' is not recorded for some projects (for example `"PRAD_TCGA"`).
#'
#' @return A data frame with one row per patient and the columns
#'   `patient_id`, `project`, `age`, `sex` (factor: Female, Male), `race`,
#'   `ethnicity`, `stage`, `stage_group` (factor: I, II, III, IV), `tnm`,
#'   `tumor_status` (factor: Tumor free, With tumor), `os_days`,
#'   `os_months`, `os_event` (1 = dead, 0 = censored) and `os_note`
#'   (`NA` when the survival data are usable, otherwise the reason).
#'
#' **Example data.** The package includes a small extract of the TCGA
#' clinical patient table with the bladder (`"BLCA_TCGA"`) and clear cell
#' renal cell carcinoma (`"KIRC_TCGA"`) patients and only the columns used
#' here. Its path is given by
#' `system.file("extdata", "tcga_blca_kirc_clinical.txt", package = "Rclass")`.
#'
#' @examples
#' file <- system.file("extdata", "tcga_blca_kirc_clinical.txt",
#'                     package = "Rclass")
#' blca <- tidy_tcga_clinical(file, project = "BLCA_TCGA")
#' head(blca)
#' table(blca$stage_group, useNA = "ifany")
#'
#' @export
tidy_tcga_clinical <- function(file, project = NULL) {
  if (!file.exists(file)) {
    stop("File not found: ", file)
  }

  raw <- utils::read.delim(file, stringsAsFactors = FALSE,
                           check.names = FALSE,
                           na.strings = c("", "NA"))

  required <- c("bcr_patient_barcode", "Project_ID", "vital_status",
                "days_to_death", "days_to_last_followup", "days_to_birth",
                "gender", "race_list", "ethnicity",
                "stage_event_pathologic_stage", "stage_event_tnm_categories",
                "person_neoplasm_cancer_status")
  missing_cols <- setdiff(required, names(raw))
  if (length(missing_cols) > 0) {
    stop("The file is missing these columns: ",
         paste(missing_cols, collapse = ", "))
  }

  if (!is.null(project)) {
    unknown <- setdiff(project, unique(raw$Project_ID))
    if (length(unknown) > 0) {
      stop("Unknown project(s): ", paste(unknown, collapse = ", "))
    }
    raw <- raw[raw$Project_ID %in% project, , drop = FALSE]
  }

  surv <- derive_overall_survival(raw)
  report_survival_notes(surv$os_note)

  data.frame(
    patient_id   = raw$bcr_patient_barcode,
    project      = raw$Project_ID,
    age          = -to_number(raw$days_to_birth) / 365.25,
    sex          = factor(raw$gender, levels = c("FEMALE", "MALE"),
                          labels = c("Female", "Male")),
    race         = raw$race_list,
    ethnicity    = raw$ethnicity,
    stage        = raw$stage_event_pathologic_stage,
    stage_group  = collapse_stage(raw$stage_event_pathologic_stage),
    tnm          = raw$stage_event_tnm_categories,
    tumor_status = factor(raw$person_neoplasm_cancer_status,
                          levels = c("TUMOR FREE", "WITH TUMOR"),
                          labels = c("Tumor free", "With tumor")),
    os_days      = surv$os_days,
    os_months    = surv$os_days / 30.4375,
    os_event     = surv$os_event,
    os_note      = surv$os_note,
    stringsAsFactors = FALSE
  )
}

#' Convert a column to numeric, turning non-numeric entries into NA
#' @noRd
to_number <- function(x) {
  suppressWarnings(as.numeric(x))
}

#' Overall survival time, event and the reason when it cannot be used
#' @noRd
derive_overall_survival <- function(raw) {
  vital <- raw$vital_status
  days_death <- to_number(raw$days_to_death)
  days_followup <- to_number(raw$days_to_last_followup)

  os_days <- rep(NA_real_, nrow(raw))
  os_event <- rep(NA_integer_, nrow(raw))
  os_note <- rep(NA_character_, nrow(raw))

  is_dead <- !is.na(vital) & vital == "Dead"
  is_alive <- !is.na(vital) & vital == "Alive"

  os_days[is_dead] <- days_death[is_dead]
  os_event[is_dead] <- 1L
  os_days[is_alive] <- days_followup[is_alive]
  os_event[is_alive] <- 0L

  os_note[!is_dead & !is_alive] <- "missing vital status"
  os_note[is_dead & is.na(days_death)] <- "dead without days_to_death"
  os_note[is_alive & is.na(days_followup)] <-
    "alive without days_to_last_followup"
  os_note[!is.na(os_days) & os_days < 0] <- "negative survival time"

  unusable <- !is.na(os_note)
  os_days[unusable] <- NA_real_
  os_event[unusable] <- NA_integer_

  list(os_days = os_days, os_event = os_event, os_note = os_note)
}

#' Report how many patients have unusable survival data, by reason
#' @noRd
report_survival_notes <- function(os_note) {
  counts <- table(os_note)
  if (length(counts) == 0) {
    return(invisible(NULL))
  }
  message("Survival data set to NA for ", sum(counts), " patient(s):")
  for (reason in names(counts)) {
    message("  ", reason, ": ", counts[[reason]])
  }
  invisible(NULL)
}

#' Collapse detailed pathologic stage to I, II, III or IV
#' @noRd
collapse_stage <- function(stage) {
  group <- sub("^Stage (IV|III|II|I)[A-C]?$", "\\1", stage)
  group[!group %in% c("I", "II", "III", "IV")] <- NA_character_
  factor(group, levels = c("I", "II", "III", "IV"))
}
