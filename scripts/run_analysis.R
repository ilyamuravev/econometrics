# Итоговые расчёты для презентации. Запуск из корня: Rscript scripts/run_analysis.R
source("scripts/clean_iqr.R")

# ---- outcome-code ----
panel <- readRDS("data/krasnodar_panel_clean.rds")
panel$rev_per_worker <- panel$revenue / panel$employees_count
panel$log_rpw <- log(panel$rev_per_worker)
# ---- validate-input ----
panel <- panel[order(panel$tin, panel$year), ]
panel$log_population <- log1p(panel$settl_population)
required <- c("tin", "year", "log_rpw", "log_emp", "small", "auto",
              "ln_dist_krasnodar", "log_population", "settlement_id")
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

fit_panel <- function(data) {
  y <- data$log_rpw
  X <- model.matrix(~ log_emp + small, data)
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
  fe_sse <- c(sum(y_within^2), sum(lm.fit(years_within, y_within)$residuals^2))
  stopifnot(all(vapply(fits, function(fit) fit$rank == length(fit$coefficients), logical(1L))),
            all(sse[["pooled"]] + 1e-8 >= sse[c("year_fe", "firm_fe")]),
            all(sse[c("year_fe", "firm_fe")] + 1e-8 >= sse[["two_way_fe"]]))
# ---- r2-code ----
  overall_r2 <- 1 - unname(sse) / sum((y - mean(y))^2)
  within_r2 <- 1 - unname(sse[3:4]) / fe_sse
# ---- panel-summary ----
  data.frame(spec = names(fits), n = nrow(data), firms = length(unique(data$tin)),
             r2 = overall_r2, within_r2 = c(NA_real_, NA_real_, within_r2))
}

describe <- function(data) {
  quartiles <- quantile(data$rev_per_worker, c(.25, .75), names = FALSE)
  data.frame(n = nrow(data), firms = length(unique(data$tin)),
             first_year = min(data$year), last_year = max(data$year),
             median_rpw = median(data$rev_per_worker),
             p25_rpw = quartiles[1L], p75_rpw = quartiles[2L])
}

distance_formula <- log_rpw ~ ln_dist_krasnodar * auto + log_emp + small + log_population

distance_fit <- function(data, label, with_year) {
  formula <- if (with_year) update(distance_formula, . ~ . + factor(year)) else distance_formula
  fit <- lm(formula, data, na.action = na.fail)
  X <- model.matrix(fit)
  cluster_scores <- rowsum(X * residuals(fit), data$settlement_id)
  n <- nrow(X)
  k <- ncol(X)
  g <- nrow(cluster_scores)
  stopifnot(fit$rank == k, g > 1L, n > k)
  bread <- solve(crossprod(X))
  vcov_cluster <- (g / (g - 1)) * ((n - 1) / (n - k)) *
    bread %*% crossprod(cluster_scores) %*% bread

  contrast <- matrix(0, nrow = 2L, ncol = k, dimnames = list(NULL, colnames(X)))
  contrast[, "ln_dist_krasnodar"] <- 1
  contrast[2L, "ln_dist_krasnodar:auto"] <- 1
  estimate <- drop(contrast %*% coef(fit))
  se <- sqrt(diag(contrast %*% vcov_cluster %*% t(contrast)))
  half_width <- qt(.975, g - 1L) * se
  list(
    distance = data.frame(sample = label, sector = c("retail", "auto"),
                          n = n, clusters = g, estimate = estimate, se = se,
                          conf_low = estimate - half_width, conf_high = estimate + half_width,
                          p_value = 2 * pt(abs(estimate / se), g - 1L, lower.tail = FALSE)),
    stats = data.frame(spec = "geography", n = n, firms = length(unique(data$tin)),
                       r2 = summary(fit)$r.squared, within_r2 = NA_real_)
  )
}

lag_pairs <- function(data) {
  prev <- seq_len(nrow(data) - 1L)
  next_row <- prev + 1L
  adjacent <- data$tin[prev] == data$tin[next_row] &
    data$year[prev] + 1L == data$year[next_row] & data$auto[prev] == data$auto[next_row]
  out <- data[prev[adjacent], ]
  out$lag_log_rpw <- out$log_rpw
  out[c("year", "log_rpw")] <- data[next_row[adjacent], c("year", "log_rpw")]
  out
}

forecast_stats <- function(prediction, actual) {
  stopifnot(all(is.finite(prediction)), length(prediction) == length(actual))
  c(r2 = r_squared(actual, prediction), rmse = sqrt(mean((actual - prediction)^2)))
}

forecast_models <- function(train, test, label) {
  formulas <- list(
    geography = update(distance_formula, . ~ . + year),
    lag = log_rpw ~ lag_log_rpw + auto + year + log_emp + small,
    lag_geography = update(distance_formula, . ~ . + year + lag_log_rpw)
  )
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
models <- fit_panel(main)
sensitivity <- fit_panel(filtered)
distance_base <- distance_fit(main, "main", with_year = TRUE)
distance_iqr <- distance_fit(filtered, "iqr", with_year = TRUE)
distance_slice <- distance_fit(slice, "slice_2023", with_year = FALSE)
distance <- rbind(distance_base$distance, distance_iqr$distance, distance_slice$distance)
distance$doubling_pct <- 100 * expm1(distance$estimate * log(2))
distance$doubling_conf_low <- 100 * expm1(distance$conf_low * log(2))
distance$doubling_conf_high <- 100 * expm1(distance$conf_high * log(2))
distance_changes <- tapply(main$ln_dist_krasnodar, main$tin, function(x) diff(range(x)) > 1e-10)
geography_changes <- data.frame(firms = length(distance_changes), firms_changing_distance = sum(distance_changes))
lag_all <- lag_pairs(panel)
test <- subset(lag_all, year == 2023L)
train <- subset(lag_all, year < 2023L)
filtered_train <- lag_pairs(clean_iqr(subset(panel, year < 2023L), "rev_per_worker")$data)
stopifnot(nrow(filtered_train) < nrow(train))
persistence <- forecast_stats(test$lag_log_rpw, test$log_rpw)
forecast <- rbind(forecast_models(train, test, "original"),
                  forecast_models(filtered_train, test, "iqr"),
                  data.frame(spec = "persistence", n_train = NA_integer_, n_test = nrow(test),
                             r2 = persistence[["r2"]], rmse = persistence[["rmse"]], training = "none"))

tables <- list(sample = sample, by_year = by_year, models = models, distance = distance,
               geography_changes = geography_changes, sensitivity = sensitivity,
               iqr_log = iqr$log, cross_section = distance_slice$stats, forecast = forecast)
dir.create("results/submission", recursive = TRUE, showWarnings = FALSE)
for (name in names(tables)) {
  write.csv(tables[[name]], file.path("results/submission", paste0(name, ".csv")), row.names = FALSE)
}

dir.create("figures/submission", recursive = TRUE, showWarnings = FALSE)
png("figures/submission/income_by_year.png", width = 8, height = 4, units = "in", res = 175,
    type = "cairo", bg = "transparent")
plot_income(by_year)
invisible(dev.off())
png("figures/submission/distance.png", width = 8, height = 4, units = "in", res = 175,
    type = "cairo", bg = "transparent")
plot_distance(distance)
invisible(dev.off())
