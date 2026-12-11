# Запуск из корня проекта: Rscript scripts/recalculate_iqr.R
source("scripts/clean_iqr.R")

panel_stats <- function(run) {
  counts <- function(fits) vapply(fits, nobs, numeric(1L))
  fixest_r2 <- function(fits) vapply(fits, fixest::r2, numeric(1L), type = "r2")
  rows <- function(section, model, n, r_squared, within_r2 = NA_real_) {
    data.frame(section, model, n, r_squared, within_r2, row.names = NULL)
  }
  with(as.list(run), rbind(
    rows("main", names(models), vapply(models, `[[`, numeric(1L), "n"),
         vapply(models, `[[`, numeric(1L), "r2"),
         vapply(models, `[[`, numeric(1L), "within_r2")),
    rows("controls", names(geo_models), counts(geo_models), fixest_r2(geo_models)),
    rows("geography_fe", names(geo_fixed_effects), counts(geo_fixed_effects),
         fixest_r2(geo_fixed_effects)),
    rows("static", c("pooled", "cross_section_2023"), counts(list(pooled_e, cross_section_e)),
         fixest_r2(list(pooled_e, cross_section_e))),
    rows("validation_fit", colnames(validation), nrow(main), validation["r2", ]),
    rows("validation_holdout_conditional", colnames(validation), nrow(main), validation["validation", ]),
    rows("lag_fit", names(lag_models), counts(lag_models), fixest_r2(lag_models))
  ))
}

forecast_stats <- function(run, test) {
  forecast <- function(formula) {
    trend <- update(formula, . ~ . - period + year)
    predict(lm(trend, run$train_lag), newdata = test)
  }
  predictions <- lapply(run$lag_formulas, forecast)
  predictions[["Прошлогодний уровень фирмы"]] <- test$lag_log_rpw
  tss <- sum((test$log_rpw - mean(test$log_rpw))^2)
  r2 <- vapply(predictions, function(predicted) {
    1 - sum((test$log_rpw - predicted)^2) / tss
  }, numeric(1L))
  data.frame(section = "forecast_2023_fixed_test", model = names(r2), n = nrow(test),
             r_squared = unname(r2), within_r2 = NA_real_)
}

compare_r2 <- function(before, after, keys) {
  stopifnot(!anyDuplicated(before[keys]), !anyDuplicated(after[keys]))
  stats <- intersect(c("n", "r_squared", "within_r2"), names(before))
  paired <- merge(before[c(keys, stats)], after[c(keys, stats)], by = keys,
                  suffixes = c("_before", "_after"), sort = FALSE)
  stopifnot(nrow(paired) == nrow(before), nrow(paired) == nrow(after),
            all(is.finite(paired$r_squared_before)), all(is.finite(paired$r_squared_after)))
  paired$delta_r2_pp <- 100 * (paired$r_squared_after - paired$r_squared_before)
  if ("within_r2" %in% stats) {
    paired$delta_within_r2_pp <- 100 * (paired$within_r2_after - paired$within_r2_before)
  }
  paired
}

recalculate <- function() {
  project <- normalizePath(".")
  scratch <- tempfile("regression-iqr-")
  dir.create(scratch)
  on.exit({
    setwd(project)
    unlink(scratch, recursive = TRUE)
  })
  for (folder in c("data", "results", "figures", "docs")) dir.create(file.path(scratch, folder))
  output <- file.path(project, "results/iqr")

  run_script <- function(root, script, data, panel = FALSE) {
    setwd(scratch)
    if (panel) {
      saveRDS(data, "data/krasnodar_panel_clean.rds")
    } else {
      write.csv(data, "data/krasnodar_2023_regression.csv", row.names = FALSE)
    }
    run <- new.env()
    invisible(capture.output(sys.source(file.path(project, root, "scripts", script), run)))
    run
  }

  cross_section <- function(root, label) {
    d <- read.csv(file.path(project, root, "data/krasnodar_2023_regression.csv"),
                  colClasses = c(tin = "character", oktmo = "character"))
    d$profit_per_worker <- (d$revenue - d$expenditure) / d$employees_count
    eligible <- is.finite(d$ln_settl_pop)
    profit <- clean_iqr(d, "profit_per_worker", 2023L, eligible)
    income <- clean_iqr(d, "rev_per_worker", 2023L, eligible)
    inputs <- list(profit_regression = profit, profit_road = profit,
                   profit_noncenter = profit, income_regression = income)
    scripts <- c(profit_regression = "regression_profit.R", profit_road = "regression_profit_road.R",
                 profit_noncenter = "regression_profit_noncenter.R", income_regression = "regression_income.R")
    if (label == "archive") scripts <- scripts[names(scripts) != "income_regression"]
    keys <- list(profit_regression = "model", profit_road = c("model", "center", "sample", "distance"),
                 profit_noncenter = c("model", "center", "sample", "distance"),
                 income_regression = c("model", "sample", "distance", "outcome"))
    tables <- lapply(names(scripts), function(family) {
      summary_file <- paste0("results/", family, "_summary.csv")
      run_script(root, scripts[[family]], d)
      before <- read.csv(file.path(scratch, summary_file))
      run_script(root, scripts[[family]], inputs[[family]]$data)
      after <- read.csv(file.path(scratch, summary_file))
      list(family = family, comparison = compare_r2(before, after, keys[[family]]),
           coefficients = read.csv(file.path(scratch, "results", paste0(family, "_coefficients.csv"))))
    })
    list(label = label, tables = tables, log = if (label == "archive") profit$log else
           rbind(profit$log, income$log))
  }

  archive <- cross_section("archive/project_A", "archive")
  current <- cross_section(".", "current")
  panel <- readRDS(file.path(project, "data/krasnodar_panel_clean.rds"))
  cleaned <- clean_iqr(panel, "rev_per_worker")
  original <- run_script(".", "regression_panel.R", panel, panel = TRUE)
  filtered <- run_script(".", "regression_panel.R", cleaned$data, panel = TRUE)
  test <- original$test_lag
  forecast_before <- forecast_stats(original, test)
  stopifnot(isTRUE(all.equal(forecast_before$r_squared, unname(original$lag_forecast["r2", ]))))
  comparison <- compare_r2(
    rbind(panel_stats(original), forecast_before),
    rbind(panel_stats(filtered), forecast_stats(filtered, test)),
    c("section", "model")
  )

  setwd(project)
  for (run in list(archive, current)) {
    folder <- file.path(output, run$label)
    dir.create(folder, recursive = TRUE, showWarnings = FALSE)
    write.csv(run$log, file.path(folder, "cleaning_log.csv"), row.names = FALSE)
    for (table in run$tables) {
      write.csv(table$comparison, file.path(folder, paste0(table$family, "_r2.csv")), row.names = FALSE)
      write.csv(table$coefficients, file.path(folder, paste0(table$family, "_coefficients.csv")),
                row.names = FALSE)
    }
  }
  write.csv(comparison, file.path(output, "panel_r2.csv"), row.names = FALSE)
  write.csv(cleaned$log, file.path(output, "panel_cleaning_log.csv"), row.names = FALSE)
  write.csv(filtered$results, file.path(output, "panel_coefficients.csv"), row.names = FALSE)
  write.csv(filtered$tests, file.path(output, "panel_tests.csv"), row.names = FALSE)
}

recalculate()
