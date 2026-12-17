#' Plot a Kaplan-Meier survival curve
#'
#' @description
#' Draws a publication-ready Kaplan-Meier curve from the output of
#' [tidy_tcga_clinical()], optionally split by a grouping variable, with a
#' 95% confidence band, censoring marks, a log-rank p-value and a
#' number-at-risk table.
#'
#' @param data A data frame, usually from [tidy_tcga_clinical()].
#' @param group Name of the column to split the curves by, for example
#'   `"stage_group"`. The default, `NULL`, draws a single curve.
#' @param time Name of the survival time column. Default `"os_months"`.
#' @param event Name of the event column (1 = event, 0 = censored).
#'   Default `"os_event"`.
#' @param conf_int Logical. Draw the 95% confidence band? Default `TRUE`.
#' @param risk_table Logical. Add the number-at-risk table? Default `TRUE`.
#' @param pvalue Logical. Show the log-rank p-value when `group` is given?
#'   Default `TRUE`.
#' @param break_by Spacing of the x-axis breaks, in the unit of `time`.
#'   Default `12` (one year when `time` is in months).
#' @param xlab,ylab Axis labels.
#' @param title Optional plot title.
#' @param palette Colours for the groups. The default is the colour-blind
#'   friendly Okabe-Ito palette.
#'
#' @details
#' Rows with a missing `time`, `event` or `group` are dropped before fitting,
#' and the number dropped is reported with [message()]. The p-value comes
#' from the log-rank test ([survival::survdiff()]).
#'
#' @return A ggplot object, which can be modified further with ggplot2
#'   functions or saved with [ggplot2::ggsave()].
#'
#' @examples
#' file <- system.file("extdata", "tcga_blca_kirc_clinical.txt",
#'                     package = "Rclass")
#' blca <- tidy_tcga_clinical(file, project = "BLCA_TCGA")
#'
#' # One curve for all patients
#' plot_km(blca)
#'
#' # One curve per stage
#' plot_km(blca, group = "stage_group")
#'
#' @export
plot_km <- function(data, group = NULL, time = "os_months",
                    event = "os_event", conf_int = TRUE, risk_table = TRUE,
                    pvalue = TRUE, break_by = 12, xlab = "Months",
                    ylab = "Overall survival probability", title = NULL,
                    palette = okabe_ito) {
  d <- prepare_survival_data(data, time, event, group)

  if (is.null(group)) {
    formula <- survival::Surv(time, event) ~ 1
  } else {
    formula <- survival::Surv(time, event) ~ group
  }
  fit <- ggsurvfit::survfit2(formula, data = d)

  p <- ggsurvfit::ggsurvfit(fit, linewidth = 0.8)
  if (conf_int) {
    p <- p + ggsurvfit::add_confidence_interval()
  }
  p <- p + ggsurvfit::add_censor_mark(size = 2, alpha = 0.7)
  if (risk_table) {
    p <- p + ggsurvfit::add_risktable(risktable_stats = "n.risk")
  }

  max_time <- max(d$time)
  p <- p +
    ggsurvfit::scale_ggsurvfit(
      x_scales = list(breaks = seq(0, max_time, by = break_by))
    ) +
    ggplot2::labs(x = xlab, y = ylab, title = title)

  if (!is.null(group)) {
    n_groups <- nlevels(d$group)
    if (length(palette) < n_groups) {
      stop("palette has ", length(palette), " colours but ", group,
           " has ", n_groups, " groups")
    }
    p <- p +
      ggplot2::scale_color_manual(values = palette[seq_len(n_groups)],
                                  name = group) +
      ggplot2::scale_fill_manual(values = palette[seq_len(n_groups)],
                                 name = group)
    if (pvalue) {
      p <- p + ggplot2::annotate(
        "text", x = 0, y = 0.05, hjust = 0,
        label = format_logrank(d)
      )
    }
  }

  p
}

#' Okabe-Ito colour-blind friendly palette, blue and vermillion first
#' @noRd
okabe_ito <- c("#0072B2", "#D55E00", "#009E73", "#E69F00",
               "#CC79A7", "#56B4E9", "#F0E442", "#000000")

#' Build a data frame with standard time, event and group columns
#'
#' Drops rows with missing values and reports how many were dropped.
#' @noRd
prepare_survival_data <- function(data, time, event, group = NULL) {
  needed <- c(time, event, group)
  missing_cols <- setdiff(needed, names(data))
  if (length(missing_cols) > 0) {
    stop("Column(s) not found in data: ",
         paste(missing_cols, collapse = ", "))
  }

  d <- data.frame(time = data[[time]], event = data[[event]])
  if (!is.null(group)) {
    g <- data[[group]]
    d$group <- if (is.factor(g)) droplevels(g) else factor(g)
  }

  keep <- stats::complete.cases(d)
  if (any(!keep)) {
    message("Dropped ", sum(!keep), " row(s) with missing ",
            paste(needed, collapse = ", "))
  }
  d <- d[keep, , drop = FALSE]
  if (!is.null(group)) {
    d$group <- droplevels(d$group)
  }
  if (nrow(d) == 0) {
    stop("No rows left after removing missing values")
  }
  d
}

#' Log-rank p-value as a label
#' @noRd
format_logrank <- function(d) {
  test <- survival::survdiff(survival::Surv(time, event) ~ group, data = d)
  p <- stats::pchisq(test$chisq, df = length(test$n) - 1,
                     lower.tail = FALSE)
  paste("Log-rank", format_p(p))
}

#' Format a p-value for display
#' @noRd
format_p <- function(p) {
  ifelse(is.na(p), "p = NA",
         ifelse(p < 0.001, "p < 0.001", paste0("p = ", sprintf("%.3f", p))))
}
