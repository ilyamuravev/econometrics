# Запуск из корня проекта: Rscript scripts/check_archived_cleaning.R
check_cleaning <- function() {
  archive <- normalizePath("archive/project_A")
  scratch <- tempfile()
  dir.create(scratch)
  previous <- setwd(scratch)
  on.exit(setwd(previous))
  dir.create("results")
  stopifnot(file.symlink(file.path(archive, "data"), "data"))
  invisible(capture.output(source(file.path(archive, "scripts/regression_profit.R"),
                                  local = TRUE)))

  formula <- formula(models$controls)
  samples <- list(archive = d, profit_trim = trimmed,
                  industry_revenue_trim = subset(d, outlier_1_99 == 0),
                  two_or_more_workers = subset(d, employees_count >= 2))
  results <- lapply(samples, function(sample) {
    model <- lm(formula, data = sample)
    stats <- cluster_table(model, sample$settlement_id)
    row <- subset(stats, term == "ln_dist_krasnodar")
    data.frame(n = nobs(model), clusters = length(unique(sample$settlement_id)),
               row[c("estimate", "conf_low", "conf_high", "p_value")])
  })
  saved <- read.csv(file.path(archive, "results/profit_regression_coefficients.csv"))
  baseline <- subset(saved, model == "controls" & term == "ln_dist_krasnodar")
  stopifnot(isTRUE(all.equal(results$archive$estimate, baseline$estimate)))
  print(do.call(rbind, results), digits = 5)
  print(q)
}
check_cleaning()
