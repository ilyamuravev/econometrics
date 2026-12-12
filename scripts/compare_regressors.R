# Запуск из корня: Rscript scripts/compare_regressors.R
source("scripts/regressor_features.R")
panel <- readRDS("data/krasnodar_panel_clean.rds")
panel <- panel[order(panel$tin, panel$year), ]
panel$log_rpw <- log(panel$revenue / panel$employees_count)
panel <- add_regressor_features(panel)
stopifnot(!anyDuplicated(panel[c("tin", "year")]))

firm_count <- table(panel$tin)
main <- panel[firm_count[panel$tin] >= 2L, ]
slice <- subset(panel, year == 2023L)
road_slice <- add_road_regressors(slice, read.csv("data/road_distances.csv"))
# В моделях с лагом все признаки фирмы и территории относятся к t−1.
prev <- seq_len(nrow(panel) - 1L)
next_row <- prev + 1L
pair <- which(panel$tin[prev] == panel$tin[next_row] &
                panel$year[prev] + 1L == panel$year[next_row] &
                panel$auto[prev] == panel$auto[next_row])
lagged <- panel[pair, ]
lagged$lag_log_rpw <- lagged$log_rpw
lagged[c("log_rpw", "year")] <- panel[pair + 1L, c("log_rpw", "year")]

distance <- "ln_dist_krasnodar * auto"
geo <- paste(distance, "+ log_emp + small + log_population")
size <- "log_emp + small"
lag_size <- paste("lag_log_rpw + auto +", size)
specs <- data.frame(
  rhs = c(distance, geo, geo, geo, rep(size, 4L), geo, lag_size,
          paste(geo, "+ lag_log_rpw"), paste(geo, "+ lag_log_rpw + nearest_center"), geo),
  year_fe = seq_len(13L) %in% c(4L, 6L, 8:12),
  firm_fe = seq_len(13L) %in% 7:8,
  geography = seq_len(13L) %in% c(1:4, 9L, 11:13)
)
samples <- list(slice, slice, main, main, main, main, main, main,
                lagged, lagged, lagged, lagged, road_slice)

demean <- function(x, group) {
  id <- match(group, unique(group))
  averages <- rowsum(x, id, reorder = FALSE) / tabulate(id)
  x - averages[id, , drop = FALSE]
}

fit_stats <- function(formula, data, year_fe, firm_fe) {
  mf <- model.frame(formula, data, na.action = na.fail)
  y <- model.response(mf)
  x <- model.matrix(formula, mf)[, -1L, drop = FALSE]
  stopifnot(all(is.finite(y)), all(is.finite(x)))
  sst <- sum((y - mean(y))^2)
  fe_x <- model.matrix(if (year_fe) ~ factor(year) else ~ 1, data)
  if (firm_fe) {
    within <- demean(cbind(y, x, fe_x[, -1L, drop = FALSE]), data$tin)
    y <- within[, 1L]
    x <- within[, seq_len(ncol(x)) + 1L, drop = FALSE]
    fe_x <- within[, -(seq_len(ncol(x) + 1L)), drop = FALSE]
  }
  fe_fit <- lm.fit(fe_x, y)
  fit <- lm.fit(cbind(fe_x, x), y)
  sse <- sum(fit$residuals^2)
  fe_sse <- sum(fe_fit$residuals^2)
  fe_rank <- fe_fit$rank + if (firm_fe) length(unique(data$tin)) else 0L
  df <- nrow(data) - fit$rank - (fe_rank - fe_fit$rank)
  stopifnot(df > 0L)
  c(r2 = 1 - sse / sst,
    within_r2 = if (year_fe || firm_fe) 1 - sse / fe_sse else NA_real_,
    adj_r2 = 1 - (sse / df) / (sst / (nrow(data) - 1L)),
    adj_within_r2 = if (year_fe || firm_fe) 1 - (sse / df) / (fe_sse / (nrow(data) - fe_rank)) else NA_real_,
    regressors_df = fit$rank - fe_fit$rank)
}

forecast_stats <- function(data, year, formula = NULL) {
  test <- data[data$year == year, ]
  prediction <- test$lag_log_rpw
  if (!is.null(formula)) {
    train <- data[data$year < year, ]
    fit <- lm(formula, train, na.action = na.fail)
    stopifnot(fit$rank == length(coef(fit)))
    prediction <- predict(fit, test)
  }
  stopifnot(length(prediction) == nrow(test), all(is.finite(prediction)))
  squared_error <- (test$log_rpw - prediction)^2
  c(sse = sum(squared_error), sst = sum((test$log_rpw - mean(test$log_rpw))^2), n = nrow(test))
}

compare <- function(model) {
  spec <- specs[model, ]
  data <- samples[[model]]
  baseline <- reformulate(spec$rhs, "log_rpw")
  variants <- list(baseline = baseline)
  if (model == 1L) {
    variants$firm_controls <- update(baseline, . ~ . + log_emp + small)
    baseline <- update(baseline, . ~ . + log_emp + small + log_population)
    variants$firm_and_population <- baseline
  }
  variants$size_curve <- update(baseline, . ~ . + I(log_emp^2))
  variants$without_small <- update(baseline, . ~ . - small)
  okved_update <- reformulate(c(".", "auto", okved_terms))
  variants$okved <- update(baseline, okved_update)
  variants$size_by_industry <- update(baseline, . ~ . + log_emp * auto)
  variants$firm_characteristics <- update(update(variants$size_curve, okved_update), . ~ . + log_emp:auto)
  if (spec$geography) {
    variants$without_population <- update(baseline, . ~ . - log_population)
    variants$geography <- update(baseline, . ~ . + ln_dist_nearest + urban + I(log_population^2))
    variants$distance_curve <- update(baseline, . ~ . + I(ln_dist_krasnodar^2) * auto)
    variants$combined <- update(variants$firm_characteristics,
                                . ~ . + ln_dist_nearest + urban + I(log_population^2))
  }
  if (model %in% 9:12) {
    variants$lag_cost <- update(baseline, . ~ . + ln_cost_per_worker)
    if (model != 9L) {
      variants$lag_only <- log_rpw ~ lag_log_rpw
      variants$lag_only_curve <- log_rpw ~ lag_log_rpw + I(lag_log_rpw^2)
      variants$lag_by_industry <- update(baseline, . ~ . + lag_log_rpw:auto)
      variants$lag_curve <- update(baseline, . ~ . + I(lag_log_rpw^2))
      variants$lag_combined <- update(variants$firm_characteristics,
                                     . ~ . + ln_cost_per_worker + lag_log_rpw:auto + I(lag_log_rpw^2))
    }
  }

  do.call(rbind, lapply(names(variants), function(variant) {
    formula <- variants[[variant]]
    stats <- fit_stats(formula, data, spec$year_fe, spec$firm_fe)
    row <- data.frame(model, variant, n = nrow(data), as.list(stats),
                      cv_r2 = NA_real_, r2_2023 = NA_real_, rmse_2023 = NA_real_,
                      formula = paste(deparse(formula, width.cutoff = 500L), collapse = " "))
    if (model %in% 9:12) {
      trend <- update(formula, . ~ . + year)
      cv <- rowSums(vapply(2021:2022, function(year) forecast_stats(data, year, trend), numeric(3L)))
      holdout <- forecast_stats(data, 2023L, trend)
      row$cv_r2 <- 1 - cv[["sse"]] / cv[["sst"]]
      row$r2_2023 <- 1 - holdout[["sse"]] / holdout[["sst"]]
      row$rmse_2023 <- sqrt(holdout[["sse"]] / holdout[["n"]])
    }
    row
  }))
}

results <- do.call(rbind, lapply(seq_len(nrow(specs)), compare))
baseline <- subset(results, variant == "baseline")
reference <- read.csv("results/submission/model_stats.csv")
reference <- reference[match(baseline$model, reference$model), ]
stopifnot(identical(baseline$n, reference$n))
baseline_row <- match(results$model, baseline$model)
results$delta_r2_pp <- (results$r2 - baseline$r2[baseline_row]) * 100
results$delta_within_r2_pp <- (results$within_r2 - baseline$within_r2[baseline_row]) * 100

persistence_cv <- forecast_stats(lagged, 2021L) + forecast_stats(lagged, 2022L)
persistence_holdout <- forecast_stats(lagged, 2023L)
persistence <- results[NA_integer_, ]
persistence$variant <- "persistence"
persistence$n <- persistence_holdout[["n"]]
persistence$cv_r2 <- 1 - persistence_cv[["sse"]] / persistence_cv[["sst"]]
persistence$r2_2023 <- 1 - persistence_holdout[["sse"]] / persistence_holdout[["sst"]]
persistence$rmse_2023 <- sqrt(persistence_holdout[["sse"]] / persistence_holdout[["n"]])
persistence$formula <- "log_rpw = lag_log_rpw"
stopifnot(isTRUE(all.equal(persistence$r2_2023,
                          subset(read.csv("results/submission/forecast.csv"), spec == "persistence")$r2)))
write.csv(rbind(results, persistence), "results/regressor_comparison.csv", row.names = FALSE)
