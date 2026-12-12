# Итоговые расчёты для презентации. Запуск из корня: Rscript scripts/run_analysis.R
source("scripts/clean_iqr.R")
source("scripts/plot_submission_geography.R")
source("scripts/regressor_features.R")

# ---- outcome-code ----
panel <- readRDS("data/krasnodar_panel_clean.rds")
panel$rev_per_worker <- panel$revenue / panel$employees_count
panel$log_rpw <- log(panel$rev_per_worker)
# ---- validate-input ----
panel <- panel[order(panel$tin, panel$year), ]
panel <- add_regressor_features(panel)
required <- c("tin", "year", "log_rpw", "log_emp", "small", "auto",
              "ln_dist_krasnodar", "ln_dist_nearest", "log_population", "urban",
              "ln_cost_per_worker", okved_terms, "settlement_id")
stopifnot(!anyDuplicated(panel[c("tin", "year")]),
          all(complete.cases(panel[required])),
          all(is.finite(as.matrix(panel[setdiff(required, c("tin", "settlement_id"))]))),
          all(panel$rev_per_worker > 0), all(panel$employees_count > 0))

repeated_firms <- function(data) {
  counts <- table(data$tin)
  data[counts[data$tin] >= 2L, , drop = FALSE]
}

demean <- function(x, firm) {
  groups <- match(firm, unique(firm))
  averages <- rowsum(x, groups, reorder = FALSE) / tabulate(groups)
  x - averages[groups, , drop = FALSE]
}

r_squared <- function(actual, predicted) {
  1 - sum((actual - predicted)^2) / sum((actual - mean(actual))^2)
}

year_fe_sse <- function(y, year) {
  sum((y - ave(y, year))^2)
}

# ---- firm-formula ----
firm_controls <- c("log_emp * auto", "small", "I(log_emp^2)", okved_terms)
firm_formula <- reformulate(firm_controls, "log_rpw")

# ---- panel-design ----
fit_panel <- function(data) {
  y <- data$log_rpw
  X <- model.matrix(firm_formula, model.frame(firm_formula, data, na.action = na.fail))
  years <- model.matrix(~ factor(year), data)[, -1L, drop = FALSE]
  within <- demean(cbind(y, X[, -1L, drop = FALSE], years), data$tin)
  y_within <- within[, 1L]
  X_within <- within[, colnames(X)[-1L], drop = FALSE]
  years_within <- within[, colnames(years), drop = FALSE]
# ---- panel-code ----
  fits <- list(
    pooled = lm.fit(X, y),
    year_fe = lm.fit(cbind(X, years), y),
    firm_fe = lm.fit(X_within, y_within),
    two_way_fe = lm.fit(cbind(X_within, years_within), y_within)
  )
# ---- panel-fit-stats ----
  sse <- vapply(fits, function(fit) sum(fit$residuals^2), numeric(1L))
  # Для within R² базой служит модель только с теми же фиксированными эффектами.
  fe_sse <- c(year_fe = year_fe_sse(y, data$year),
              firm_fe = sum(y_within^2),
              two_way_fe = sum(lm.fit(years_within, y_within)$residuals^2))
  stopifnot(all(sse[["pooled"]] + 1e-8 >= sse[c("year_fe", "firm_fe")]),
            all(sse[c("year_fe", "firm_fe")] + 1e-8 >= sse[["two_way_fe"]]))
# ---- r2-code ----
  overall_r2 <- 1 - unname(sse) / sum((y - mean(y))^2)
  within_r2 <- 1 - unname(sse[names(fe_sse)]) / unname(fe_sse)
# ---- panel-summary ----
  stats <- data.frame(spec = names(fits), n = nrow(data), firms = length(unique(data$tin)),
                      r2 = overall_r2, within_r2 = c(NA_real_, within_r2))
  coefficients <- Map(function(fit, spec) {
    # Within-преобразование поглощает по одной степени свободы на фирму.
    absorbed <- if (spec %in% c("firm_fe", "two_way_fe")) length(unique(data$tin)) else 0L
    df <- nrow(data) - fit$rank - absorbed
    # Постоянные внутри фирмы признаки поглощаются её фиксированным эффектом.
    rank_index <- seq_len(fit$rank)
    estimated <- fit$coefficients[fit$qr$pivot[rank_index]]
    r <- qr.R(fit$qr)[rank_index, rank_index, drop = FALSE]
    se <- sqrt(diag(chol2inv(r)) * sum(fit$residuals^2) / df)
    data.frame(spec = spec, term = names(estimated),
               estimate = unname(estimated), se = se,
               p_value = 2 * pt(abs(estimated / se), df, lower.tail = FALSE))
  }, fits, names(fits))
  list(stats = stats, coefficients = do.call(rbind, coefficients))
}

describe <- function(data) {
  quartiles <- quantile(data$rev_per_worker, c(.25, .75), names = FALSE)
  data.frame(n = nrow(data), firms = length(unique(data$tin)),
             first_year = min(data$year), last_year = max(data$year),
             median_rpw = median(data$rev_per_worker),
             p25_rpw = quartiles[1L], p75_rpw = quartiles[2L])
}

# ---- geography-formulas ----
distance_formula <- reformulate(c("ln_dist_krasnodar * auto", firm_controls,
                                  "log_population", "I(log_population^2)",
                                  "ln_dist_nearest", "urban"), "log_rpw")
distance_year <- update(distance_formula, . ~ . + factor(year))

# ---- geography-inference ----
distance_fit <- function(fit, label) {
  coefficients <- coef(fit)
  terms <- names(coefficients)
  n <- nobs(fit)
  df <- df.residual(fit)
  stopifnot(!anyNA(coefficients), df > 0L)
  covariance <- vcov(fit)
  critical <- qt(.975, df)
  se_coef <- sqrt(diag(covariance))
  fit_data <- model.frame(fit)
  year <- fit_data[["factor(year)"]]
  within_r2 <- if (is.null(year)) NA_real_ else
    1 - sum(residuals(fit)^2) / year_fe_sse(model.response(fit_data), year)
  result <- list(
    coefficients = data.frame(spec = label, term = terms,
                              estimate = unname(coefficients), se = se_coef,
                              p_value = 2 * pt(abs(coefficients / se_coef), df, lower.tail = FALSE),
                              conf_low = coefficients - critical * se_coef,
                              conf_high = coefficients + critical * se_coef),
    stats = data.frame(spec = label, n = n, r2 = summary(fit)$r.squared, within_r2 = within_r2)
  )
  if (!"ln_dist_krasnodar" %in% terms) return(result)

# ---- hypothesis-contrasts ----
  contrast <- matrix(
    0, nrow = 3L, ncol = length(terms), dimnames = list(NULL, terms)
  )
  contrast[1:2, "ln_dist_krasnodar"] <- 1
  contrast[2:3, "ln_dist_krasnodar:auto"] <- 1
  estimate <- drop(contrast %*% coefficients)
  se <- sqrt(diag(
    contrast %*% covariance %*% t(contrast)
  ))
# ---- hypothesis-inference ----
  half_width <- critical * se
  tests <- data.frame(sample = label, sector = c("retail", "auto", "difference"),
                          n = n, estimate = estimate, se = se,
                          conf_low = estimate - half_width, conf_high = estimate + half_width,
                          p_value = 2 * pt(abs(estimate / se), df, lower.tail = FALSE))
  stopifnot(isTRUE(all.equal(estimate[3L], estimate[2L] - estimate[1L])))
  result$tests <- tests
  result
}

# ---- lag-pairs-code ----
lag_pairs <- function(data) {
  prev <- seq_len(nrow(data) - 1L)
  current <- prev + 1L
  keep <- data$tin[prev] == data$tin[current] &
    data$year[prev] + 1L == data$year[current] &
    data$auto[prev] == data$auto[current]
  out <- data[prev[keep], ]
  out$lag_log_rpw <- out$log_rpw
  out[c("year", "log_rpw", "rev_per_worker")] <-
    data[current[keep], c("year", "log_rpw", "rev_per_worker")]
  out
}
# ---- lag-formulas-code ----
lag_controls <- c("lag_log_rpw * auto", "I(lag_log_rpw^2)", "ln_cost_per_worker")
lag_geo <- c("ln_dist_krasnodar * auto", firm_controls, "log_population",
             lag_controls, "factor(year)")
lag_formulas <- list(
  L0 = log_rpw ~ ln_dist_krasnodar * auto + log_emp + small + log_population +
    ln_cost_per_worker + factor(year),
  L1 = reformulate(c(firm_controls, lag_controls, "factor(year)"), "log_rpw"),
  L2 = reformulate(lag_geo, "log_rpw"),
  L3 = reformulate(c(lag_geo, "nearest_center"), "log_rpw")
)

# ---- forecast-code ----
forecast_stats <- function(prediction, actual) {
  stopifnot(all(is.finite(prediction)), length(prediction) == length(actual))
  c(r2 = r_squared(actual, prediction), rmse = sqrt(mean((actual - prediction)^2)))
}

forecast_models <- function(train, test, label) {
  formulas <- setNames(lag_formulas, c("geography", "lag", "lag_geography", "lag_zones"))
  formulas <- lapply(formulas, update, . ~ . - factor(year) + year)
  stopifnot(max(train$year) < min(test$year), !anyDuplicated(test$tin))
  rows <- lapply(names(formulas), function(spec) {
    prediction <- predict(lm(formulas[[spec]], train, na.action = na.fail), newdata = test)
    stats <- forecast_stats(prediction, test$log_rpw)
    data.frame(spec = spec, n_train = nrow(train), n_test = nrow(test),
               r2 = stats[["r2"]], rmse = stats[["rmse"]], training = label)
  })
  do.call(rbind, rows)
}

plot_income <- function(by_year) {
  x <- by_year$year
  y <- by_year$median_rpw / 1e6
  lo <- by_year$p25_rpw / 1e6
  hi <- by_year$p75_rpw / 1e6
  par(mar = c(3.2, 4.3, .7, .7), mgp = c(2.6, .75, 0), family = "sans",
      col.axis = "#172A43", col.lab = "#172A43")
  plot(x, y, type = "n", ylim = c(0, max(hi) * 1.08), xlab = "", ylab = "Млн руб. на сотрудника",
       xaxt = "n", yaxt = "n", bty = "n")
  grid(nx = NA, col = "#DCE5F0", lty = 1)
  axis(1, at = x, lwd = 0, lwd.ticks = 0)
  axis(2, las = 1, lwd = 0, lwd.ticks = 0)
  polygon(c(x, rev(x)), c(lo, rev(hi)), col = "#DCE9F9", border = NA)
  lines(x, y, lwd = 3, col = "#163D7E")
  points(x, y, pch = 19, cex = 1.15, col = "#163D7E")
}

plot_distance <- function(distance) {
  rows <- subset(distance, sample == "main")
  x <- 100 * expm1(rows$estimate * log(2))
  lo <- 100 * expm1(rows$conf_low * log(2))
  hi <- 100 * expm1(rows$conf_high * log(2))
  positions <- c(2L, 1L)
  par(mar = c(4, 8.6, .7, 1), mgp = c(2.5, .8, 0), family = "sans",
      col.axis = "#172A43", col.lab = "#172A43")
  plot(x, positions, type = "n", xlim = range(c(lo, hi, 0)), ylim = c(.5, 2.5),
       xlab = "Изменение дохода на сотрудника, %", ylab = "", yaxt = "n", bty = "n")
  axis(2, at = positions, labels = c("Продуктовая\nрозница", "Автосервис"),
       las = 1, lwd = 0, lwd.ticks = 0)
  abline(v = 0, col = "#9FAFC5", lty = 2, lwd = 2)
  arrows(lo, positions, hi, positions, code = 3, angle = 90, length = .07, lwd = 2, col = "#163D7E")
  points(x, positions, pch = 19, cex = 1.2, col = "#163D7E")
}

main <- repeated_firms(panel)
iqr <- clean_iqr(panel, "rev_per_worker")
filtered <- repeated_firms(iqr$data)
slice <- subset(panel, year == 2023L)
scopes <- list(panel = panel, main = main, iqr = filtered, slice_2023 = slice)
sample <- do.call(rbind, lapply(names(scopes), function(scope) {
  data.frame(scope = scope, describe(scopes[[scope]]))
}))
by_year <- do.call(rbind, lapply(split(panel, panel$year), function(data) {
  data.frame(year = data$year[1L], describe(data)[c("n", "firms", "median_rpw", "p25_rpw", "p75_rpw")])
}))
panel_fit <- fit_panel(main)
models <- panel_fit$stats
sensitivity <- fit_panel(filtered)$stats
# ---- geography-models ----
m2 <- lm(distance_formula, data = slice, na.action = na.fail)
m3 <- lm(distance_formula, data = main, na.action = na.fail)
m4 <- lm(distance_year, data = main, na.action = na.fail)
# ---- geography-results ----
geography <- list(
  distance_fit(m2, "slice_simple"),
  distance_fit(m2, "slice_2023"),
  distance_fit(m3, "pooled_geo"),
  distance_fit(m4, "main"),
  distance_fit(lm(distance_year, filtered, na.action = na.fail), "iqr")
)
geo_tests <- do.call(rbind, lapply(geography, `[[`, "tests"))
geo_coefficients <- do.call(rbind, lapply(geography, `[[`, "coefficients"))
geo_coefficients <- geo_coefficients[c("spec", "term", "estimate", "se", "p_value")]
geo_models <- do.call(rbind, lapply(geography, `[[`, "stats"))
distance <- subset(geo_tests, sector != "difference" & sample %in% c("main", "iqr", "slice_2023"))
distance <- distance[order(match(distance$sample, c("main", "iqr", "slice_2023"))), ]
distance$doubling_pct <- 100 * expm1(distance$estimate * log(2))
distance$doubling_conf_low <- 100 * expm1(distance$conf_low * log(2))
distance$doubling_conf_high <- 100 * expm1(distance$conf_high * log(2))
distance_changes <- tapply(main$ln_dist_krasnodar, main$tin, function(x) diff(range(x)) > 1e-10)
geography_changes <- data.frame(firms = length(distance_changes), firms_changing_distance = sum(distance_changes))
# ---- lag-models-code ----
lag_all <- lag_pairs(panel)
lag_fits <- lapply(lag_formulas, lm, data = lag_all, na.action = na.fail)
lag_results <- Map(distance_fit, lag_fits, names(lag_fits))
# ---- lag-results ----
lag_iqr <- lag_pairs(iqr$data)
lag_results[["L2_iqr"]] <- distance_fit(
  lm(lag_formulas$L2, lag_iqr, na.action = na.fail), "L2_iqr"
)
lag_models <- do.call(rbind, lapply(lag_results, `[[`, "stats"))
lag_coefficients <- do.call(rbind, lapply(lag_results, `[[`, "coefficients"))
lag_tests <- do.call(rbind, lapply(lag_results, `[[`, "tests"))
lag_sample <- describe(lag_all)
# ---- correlation-code ----
cor_vars <- c("log_rpw", "lag_log_rpw", "ln_dist_krasnodar",
              "log_emp", "log_population")
correlations <- do.call(rbind, lapply(
  split(lag_all, lag_all$industry), function(data) {
  data.frame(industry = data$industry[1L], variable = cor_vars,
             cor(data[cor_vars]), row.names = NULL)
  }
))
# ---- forecast-sample ----
stopifnot(all(lag_models$n[lag_models$spec != "L2_iqr"] == nrow(lag_all)),
          lag_models$r2[lag_models$spec == "L3"] >= lag_models$r2[lag_models$spec == "L2"],
          nrow(lag_iqr) < nrow(lag_all))
test <- subset(lag_all, year == 2023L)
train <- subset(lag_all, year < 2023L)
filtered_train <- lag_pairs(clean_iqr(subset(panel, year < 2023L), "rev_per_worker")$data)
stopifnot(nrow(filtered_train) < nrow(train))
persistence <- forecast_stats(test$lag_log_rpw, test$log_rpw)
forecast <- rbind(forecast_models(train, test, "original"),
                  forecast_models(filtered_train, test, "iqr"),
                  data.frame(spec = "persistence", n_train = NA_integer_, n_test = nrow(test),
                             r2 = persistence[["r2"]], rmse = persistence[["rmse"]], training = "none"))

cross_section <- data.frame(spec = "geography", n = nrow(slice), firms = length(unique(slice$tin)),
                            r2 = geo_models$r2[geo_models$spec == "slice_2023"], within_r2 = NA_real_)
# ---- road-check ----
road <- read.csv("data/road_distances.csv")
road_slice <- add_road_regressors(slice, road)
road_km <- road$road_krasnodar[match(slice$settlement_id, road$settlement_id)]
road_fit <- distance_fit(
  lm(distance_formula, road_slice, na.action = na.fail), "slice_road"
)
road_summary <- data.frame(
  n = nrow(slice), pearson = cor(slice$dist_krasnodar, road_km),
  direct_median = median(slice$dist_krasnodar),
  road_median = median(road_km)
)
# ---- model-index ----
model_index <- data.frame(
  model = seq_len(13L),
  spec = c("slice_simple", "slice_2023", "pooled_geo", "main", models$spec,
           names(lag_formulas), "slice_road"),
  stage = rep(c("slice", "panel", "panel_fe", "lag", "road"), c(2L, 2L, 4L, 4L, 1L)),
  forecast_spec = c(rep(NA_character_, 8L), "geography", "lag", "lag_geography", "lag_zones", NA)
)
panel_stats <- models[c("spec", "n", "r2", "within_r2")]
model_stats <- merge(model_index, rbind(geo_models, panel_stats, lag_models, road_fit$stats), by = "spec")
model_stats <- model_stats[order(model_stats$model), ]
model_stats$firm_fe <- model_stats$spec %in% c("firm_fe", "two_way_fe")
model_coefficients <- merge(
  model_index[c("model", "spec")],
  rbind(geo_coefficients, panel_fit$coefficients, lag_coefficients[names(geo_coefficients)],
        road_fit$coefficients[names(geo_coefficients)]),
  by = "spec"
)
model_coefficients$term[model_coefficients$term == "auto:log_emp"] <- "log_emp:auto"
model_coefficients$term[model_coefficients$term == "auto:lag_log_rpw"] <- "lag_log_rpw:auto"
stopifnot(identical(model_stats$model, model_index$model),
          setequal(model_coefficients$model, model_index$model),
          !anyDuplicated(model_coefficients[c("model", "term")]))
tables <- list(sample = sample, by_year = by_year, models = models, distance = distance,
               cleaning = attr(panel, "cleaning_log"), geo_tests = geo_tests,
               geo_coefficients = geo_coefficients, geo_models = geo_models,
               lag_sample = lag_sample, lag_models = lag_models,
               lag_coefficients = lag_coefficients, lag_tests = lag_tests,
               model_stats = model_stats, model_coefficients = model_coefficients,
               geography_changes = geography_changes, sensitivity = sensitivity,
               iqr_log = iqr$log, cross_section = cross_section, forecast = forecast,
               road_summary = road_summary, road_tests = road_fit$tests,
               correlations = correlations)
dir.create("results/submission", recursive = TRUE, showWarnings = FALSE)
for (name in names(tables)) {
  write.csv(tables[[name]], file.path("results/submission", paste0(name, ".csv")), row.names = FALSE)
}

dir.create("figures/submission", recursive = TRUE, showWarnings = FALSE)
png("figures/submission/income_by_year.png", width = 8, height = 4, units = "in", res = 175,
    type = "cairo", bg = "transparent")
plot_income(by_year)
invisible(dev.off())

png("figures/submission/lag_income.png", width = 8, height = 4, units = "in", res = 175,
    type = "cairo", bg = "transparent")
par(mfrow = c(1, 2), mar = c(4, 4.4, 2, 0.6), mgp = c(2.6, 0.7, 0))
income_limits <- range(lag_all$lag_log_rpw, lag_all$log_rpw)
for (sector in 0:1) {
  rows <- subset(lag_all, auto == sector)
  plot(rows$lag_log_rpw, rows$log_rpw, pch = 16, cex = 0.65,
       col = adjustcolor("#163D7E", 0.25), bty = "l",
       xlim = income_limits, ylim = income_limits,
       xlab = "Лог. дохода в прошлом году", ylab = "Лог. дохода в текущем году",
       main = c("Продуктовая розница", "Автосервис")[sector + 1L])
  abline(0, 1, col = "#637896", lty = 2)
}
invisible(dev.off())

png("figures/submission/lag_distance.png", width = 8, height = 4.15, units = "in", res = 175,
    type = "cairo", bg = "transparent")
rows <- subset(lag_tests, sample %in% c("L0", "L2") & sector != "difference")
effect <- 100 * expm1(rows[c("estimate", "conf_low", "conf_high")] * log(2))
positions <- ifelse(rows$sector == "retail", 2, 1) + ifelse(rows$sample == "L0", 0.12, -0.12)
colors <- ifelse(rows$sample == "L0", "#637896", "#163D7E")
symbols <- ifelse(rows$sample == "L0", 1, 19)
par(mar = c(4, 6.8, .7, .8), mgp = c(2.6, .75, 0))
plot(effect$estimate, positions, type = "n", xlim = range(effect, 0), ylim = c(.6, 2.8),
     xlab = "Изменение дохода на сотрудника, %", ylab = "", yaxt = "n", bty = "n")
axis(2, at = c(1, 2), labels = c("Автосервис", "Розница"), las = 1, lwd = 0, lwd.ticks = 0)
abline(v = 0, col = "#9FAFC5", lty = 2)
arrows(effect$conf_low, positions, effect$conf_high, positions,
       code = 3, angle = 90, length = .055, lwd = 2, col = colors)
points(effect$estimate, positions, pch = symbols, cex = 1.15, col = colors)
legend("topright", legend = paste0("(", model_stats$model[match(c("L0", "L2"), model_stats$spec)],
                                  ") ", c("С лагом расходов", "С лагами дохода и расходов")),
       col = c("#637896", "#163D7E"), pch = c(1, 19), bty = "n")
invisible(dev.off())

png("figures/submission/lag_forecast.png", width = 8, height = 4.15, units = "in", res = 175,
    type = "cairo", bg = "transparent")
rows <- subset(forecast, training != "iqr")
ids <- model_stats$model[match(rows$spec, model_stats$forecast_spec)]
labels <- ifelse(is.na(ids), "Доход 2022 года", paste0("Модель (", ids, ")"))
colors <- rep("#91ADCE", nrow(rows))
colors[which.min(rows$rmse)] <- "#163D7E"
par(mar = c(4, 10.1, .7, .8), mgp = c(2.6, .75, 0))
positions <- barplot(rev(rows$rmse), horiz = TRUE, names.arg = rev(labels), las = 1,
                     xlim = c(0, max(rows$rmse) * 1.18), border = NA,
                     col = rev(colors), xlab = "RMSE, лог. ед.")
text(rev(rows$rmse), positions, formatC(rev(rows$rmse), digits = 3, format = "f", decimal.mark = ","),
     pos = 4)
invisible(dev.off())
plot_submission_geography(slice, lag_all)
png("figures/submission/distance.png", width = 8, height = 4, units = "in", res = 175,
    type = "cairo", bg = "transparent")
plot_distance(distance)
invisible(dev.off())
png("figures/submission/distance_eda.png", width = 10, height = 4, units = "in", res = 175,
    type = "cairo", bg = "transparent")
par(mfrow = c(1, 2), mar = c(4, 4.4, 2, 0.6), mgp = c(2.6, 0.7, 0))
for (sector in 0:1) {
  rows <- subset(panel, auto == sector)
  plot(rows$ln_dist_krasnodar, rows$log_rpw, pch = 16, cex = 0.65,
       col = adjustcolor("#163D7E", 0.23), bty = "l",
       xlim = range(panel$ln_dist_krasnodar), ylim = range(panel$log_rpw),
       xlab = "ln(1 + расстояние в км)", ylab = "Логарифм дохода на сотрудника",
       main = c("Продуктовая розница", "Автосервис")[sector + 1L])
}
invisible(dev.off())
