#' Draw a forest plot of subgroup hazard ratios
#'
#' @description
#' Draws the hazard ratios and 95% confidence intervals returned by
#' [subgroup_cox()] on a log scale, one row per subgroup, with the number of
#' events and patients and the interaction p-value in the labels.
#'
#' @param results A data frame returned by [subgroup_cox()].
#' @param xlab Label of the x axis. Default `"Hazard ratio (95% CI)"`.
#' @param title Optional plot title.
#' @param colour Colour of the points and lines. Default dark blue.
#'
#' @details
#' Subgroups whose hazard ratio is `NA` (for example, no events in one
#' exposure group) are listed without a point. The dashed vertical line
#' marks a hazard ratio of 1.
#'
#' @return A ggplot object.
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
#' results <- subgroup_cox(blca, exposure = "stage_2grp",
#'                         subgroups = c("sex", "age"))
#' plot_forest(results, title = "Stage III-IV vs I-II")
#'
#' @export
plot_forest <- function(results, xlab = "Hazard ratio (95% CI)",
                        title = NULL, colour = "#0072B2") {
  needed <- c("variable", "level", "n", "events", "hr", "lower", "upper",
              "p_interaction")
  missing_cols <- setdiff(needed, names(results))
  if (length(missing_cols) > 0) {
    stop("results is missing column(s): ",
         paste(missing_cols, collapse = ", "),
         "; use the output of subgroup_cox()")
  }

  r <- results
  r$label <- ifelse(
    r$variable == "Overall",
    paste0("Overall (", r$events, "/", r$n, ")"),
    paste0(r$variable, ": ", r$level, " (", r$events, "/", r$n, ")")
  )
  has_int <- !is.na(r$p_interaction)
  r$label[has_int] <- paste0(r$label[has_int], "   [interaction ",
                             format_p(r$p_interaction[has_int]), "]")
  r$hr_text <- ifelse(
    is.na(r$hr), "NA",
    sprintf("%.2f (%.2f-%.2f)", r$hr, r$lower, r$upper)
  )
  r$label <- paste0(r$label, "   HR ", r$hr_text)
  r$label <- factor(r$label, levels = rev(r$label))

  plotted <- r[!is.na(r$hr), , drop = FALSE]

  ggplot2::ggplot(r, ggplot2::aes(y = .data$label)) +
    ggplot2::geom_vline(xintercept = 1, linetype = "dashed",
                        colour = "grey50") +
    ggplot2::geom_linerange(
      data = plotted,
      ggplot2::aes(xmin = .data$lower, xmax = .data$upper),
      colour = colour, linewidth = 0.7
    ) +
    ggplot2::geom_point(
      data = plotted, ggplot2::aes(x = .data$hr),
      colour = colour, shape = 15, size = 2.5
    ) +
    ggplot2::scale_x_log10() +
    ggplot2::labs(x = xlab, y = NULL, title = title) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   panel.grid.major.y = ggplot2::element_blank())
}
