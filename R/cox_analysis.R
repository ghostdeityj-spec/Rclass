#' Hazard ratios of an exposure within subgroups
#'
#' @description
#' Fits a Cox proportional hazards model of survival on a two-level
#' exposure in the whole cohort and within each level of each subgroup
#' variable, and tests whether the effect differs between subgroups
#' (interaction test). The result can be drawn with [plot_forest()].
#'
#' @param data A data frame, usually from [tidy_tcga_clinical()].
#' @param exposure Name of the exposure column. It must have exactly two
#'   levels; the first level (or the first sorted value) is the reference.
#'   For example, a factor with levels `"I-II"` and `"III-IV"`.
#' @param subgroups Names of the columns that define the subgroups. Default
#'   `c("sex", "age", "stage_group")`. A numeric column is split at
#'   `age_cutoff`.
#' @param time,event Names of the survival time and event columns.
#'   Defaults `"os_months"` and `"os_event"`.
#' @param age_cutoff Cut-off used to split numeric subgroup columns, for
#'   example age: below the cut-off versus at or above it. Default `65`.
#'
#' @details
#' Rows with a missing time, event or exposure are dropped. Within each
#' subgroup variable, rows with a missing value of that variable are
#' left out of that variable's subgroups only.
#'
#' The interaction p-value is a likelihood-ratio test comparing the Cox
#' model with `exposure + subgroup` against `exposure * subgroup`.
#' When a subgroup has no events in one exposure group, or the model cannot
#' be fitted, its hazard ratio is `NA`.
#'
#' @return A data frame with one row for the whole cohort and one row per
#'   subgroup level, with the columns `variable`, `level`, `n`, `events`,
#'   `hr`, `lower`, `upper` (95% confidence interval), `p` (Wald test) and
#'   `p_interaction` (given on the first row of each subgroup variable).
#'
#' @seealso [plot_forest()], [sensitivity_cox()]
#'
#' @examples
#' file <- system.file("extdata", "tcga_blca_kirc_clinical.txt",
#'                     package = "Rclass")
#' blca <- tidy_tcga_clinical(file, project = "BLCA_TCGA")
#' blca$stage_2grp <- factor(
#'   ifelse(blca$stage_group %in% c("III", "IV"), "III-IV",
#'          ifelse(blca$stage_group %in% c("I", "II"), "I-II", NA)),
#'   levels = c("I-II", "III-IV")
#' )
#'
#' subgroup_cox(blca, exposure = "stage_2grp", subgroups = c("sex", "age"))
#'
#' @export
subgroup_cox <- function(data, exposure,
                         subgroups = c("sex", "age", "stage_group"),
                         time = "os_months", event = "os_event",
                         age_cutoff = 65) {
  d <- prepare_survival_data(data, time, event, exposure)
  if (nlevels(d$group) != 2) {
    stop(exposure, " must have exactly 2 levels after removing missing ",
         "values; it has ", nlevels(d$group))
  }
  names(d)[names(d) == "group"] <- "exposure"

  missing_sub <- setdiff(subgroups, names(data))
  if (length(missing_sub) > 0) {
    stop("Subgroup column(s) not found in data: ",
         paste(missing_sub, collapse = ", "))
  }
  rows_kept <- stats::complete.cases(
    data.frame(data[[time]], data[[event]], data[[exposure]])
  )
  sub_data <- data[rows_kept, subgroups, drop = FALSE]

  out <- list(cox_row(d, "Overall", "All patients"))

  for (v in subgroups) {
    s <- sub_data[[v]]
    if (is.numeric(s)) {
      s <- factor(ifelse(s < age_cutoff,
                         paste0("<", age_cutoff),
                         paste0(">=", age_cutoff)),
                  levels = c(paste0("<", age_cutoff),
                             paste0(">=", age_cutoff)))
    } else {
      s <- droplevels(as.factor(s))
    }

    p_int <- interaction_p(d, s)
    first <- TRUE
    for (lev in levels(s)) {
      in_level <- !is.na(s) & s == lev
      row <- cox_row(d[in_level, , drop = FALSE], v, lev)
      row$p_interaction <- if (first) p_int else NA_real_
      first <- FALSE
      out[[length(out) + 1]] <- row
    }
  }

  result <- do.call(rbind, out)
  rownames(result) <- NULL
  result
}

#' Unadjusted and adjusted hazard ratios, with and without early deaths
#'
#' @description
#' A sensitivity analysis for the effect of a two-level exposure on
#' survival. It reports the Cox hazard ratio in four analyses: unadjusted
#' and adjusted for `covariates`, each in all patients and after excluding
#' patients with less than `min_followup_days` of follow-up.
#'
#' @inheritParams subgroup_cox
#' @param covariates Names of the columns to adjust for. Default
#'   `c("age", "sex")`.
#' @param min_followup_days Patients whose follow-up (`days_column`) is
#'   shorter than this are excluded in the second pair of analyses.
#'   Default `30`.
#' @param days_column Name of the column with follow-up in days, used for
#'   the exclusion. Default `"os_days"`.
#'
#' @details
#' Each analysis uses the patients with complete data for the variables in
#' that model, so the adjusted analyses can include fewer patients than the
#' unadjusted ones; the `n` and `events` columns show this.
#'
#' @return A data frame with one row per analysis and the columns
#'   `analysis`, `n`, `events`, `hr`, `lower`, `upper` and `p`.
#'
#' @seealso [subgroup_cox()]
#'
#' @examples
#' file <- system.file("extdata", "tcga_blca_kirc_clinical.txt",
#'                     package = "Rclass")
#' blca <- tidy_tcga_clinical(file, project = "BLCA_TCGA")
#' blca$stage_2grp <- factor(
#'   ifelse(blca$stage_group %in% c("III", "IV"), "III-IV",
#'          ifelse(blca$stage_group %in% c("I", "II"), "I-II", NA)),
#'   levels = c("I-II", "III-IV")
#' )
#'
#' sensitivity_cox(blca, exposure = "stage_2grp")
#'
#' @export
sensitivity_cox <- function(data, exposure, covariates = c("age", "sex"),
                            time = "os_months", event = "os_event",
                            min_followup_days = 30,
                            days_column = "os_days") {
  needed <- c(exposure, covariates, time, event, days_column)
  missing_cols <- setdiff(needed, names(data))
  if (length(missing_cols) > 0) {
    stop("Column(s) not found in data: ",
         paste(missing_cols, collapse = ", "))
  }

  late <- !is.na(data[[days_column]]) &
    data[[days_column]] >= min_followup_days
  label_late <- paste0("Excluding follow-up < ", min_followup_days, " days")

  analyses <- list(
    list("All patients, unadjusted", data, character(0)),
    list("All patients, adjusted", data, covariates),
    list(paste0(label_late, ", unadjusted"), data[late, , drop = FALSE],
         character(0)),
    list(paste0(label_late, ", adjusted"), data[late, , drop = FALSE],
         covariates)
  )

  rows <- lapply(analyses, function(a) {
    adjusted_cox_row(a[[2]], exposure, a[[3]], time, event, a[[1]])
  })
  result <- do.call(rbind, rows)
  rownames(result) <- NULL
  result
}

#' Hazard ratio of the exposure in one data subset
#' @noRd
cox_row <- function(d, variable, level) {
  n <- nrow(d)
  events <- sum(d$event == 1)
  est <- fit_exposure_hr(d, survival::Surv(time, event) ~ exposure)
  data.frame(variable = variable, level = level, n = n, events = events,
             hr = est[["hr"]], lower = est[["lower"]], upper = est[["upper"]],
             p = est[["p"]], p_interaction = NA_real_,
             stringsAsFactors = FALSE)
}

#' Hazard ratio of the exposure, optionally adjusted for covariates
#' @noRd
adjusted_cox_row <- function(data, exposure, covariates, time, event,
                             label) {
  d <- data.frame(time = data[[time]], event = data[[event]],
                  exposure = data[[exposure]])
  for (cv in covariates) {
    d[[cv]] <- data[[cv]]
  }
  d <- d[stats::complete.cases(d), , drop = FALSE]
  d$exposure <- droplevels(as.factor(d$exposure))
  if (nlevels(d$exposure) != 2) {
    stop(exposure, " must have exactly 2 levels in '", label, "'")
  }

  rhs <- paste(c("exposure", covariates), collapse = " + ")
  formula <- stats::as.formula(paste("survival::Surv(time, event) ~", rhs))
  est <- fit_exposure_hr(d, formula)
  data.frame(analysis = label, n = nrow(d), events = sum(d$event == 1),
             hr = est[["hr"]], lower = est[["lower"]], upper = est[["upper"]],
             p = est[["p"]], stringsAsFactors = FALSE)
}

#' Fit a Cox model and return HR, 95% CI and p for the exposure term
#'
#' Returns NA when an exposure group has no events or the fit fails.
#' @noRd
fit_exposure_hr <- function(d, formula) {
  empty <- c(hr = NA_real_, lower = NA_real_, upper = NA_real_, p = NA_real_)
  d$exposure <- droplevels(as.factor(d$exposure))
  if (nlevels(d$exposure) != 2) {
    return(empty)
  }
  events_by_group <- tapply(d$event == 1, d$exposure, sum)
  if (any(is.na(events_by_group)) || any(events_by_group == 0)) {
    return(empty)
  }

  fit <- tryCatch(
    suppressWarnings(survival::coxph(formula, data = d)),
    error = function(e) NULL
  )
  if (is.null(fit)) {
    return(empty)
  }

  s <- summary(fit)
  term <- grep("^exposure", rownames(s$coefficients))[1]
  c(hr = s$conf.int[term, "exp(coef)"],
    lower = s$conf.int[term, "lower .95"],
    upper = s$conf.int[term, "upper .95"],
    p = s$coefficients[term, "Pr(>|z|)"])
}

#' Likelihood-ratio test for exposure-by-subgroup interaction
#' @noRd
interaction_p <- function(d, s) {
  keep <- !is.na(s)
  dd <- d[keep, , drop = FALSE]
  dd$subgroup <- droplevels(s[keep])
  if (nlevels(dd$subgroup) < 2) {
    return(NA_real_)
  }
  tryCatch({
    m0 <- suppressWarnings(survival::coxph(
      survival::Surv(time, event) ~ exposure + subgroup, data = dd))
    m1 <- suppressWarnings(survival::coxph(
      survival::Surv(time, event) ~ exposure * subgroup, data = dd))
    lr <- 2 * (m1$loglik[2] - m0$loglik[2])
    df <- sum(!is.na(stats::coef(m1))) - sum(!is.na(stats::coef(m0)))
    if (df < 1) NA_real_ else stats::pchisq(lr, df = df, lower.tail = FALSE)
  }, error = function(e) NA_real_)
}
