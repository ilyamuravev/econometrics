# Панель МСП Краснодарского края. Запуск из корня проекта с пакетом fixest.
if (!requireNamespace("fixest", quietly = TRUE)) {
  stop('Для пересборки таблиц установите fixest: install.packages("fixest")', call. = FALSE)
}
panel <- readRDS("data/krasnodar_panel_clean.rds")
panel <- panel[order(panel$tin, panel$year), ]
variables <- c("tin", "year", "log_rpw", "log_emp", "small", "auto",
               "ln_dist_krasnodar", "settl_population", "settlement_id", "nearest_center",
               "outlier_1_99", "in_center")
stopifnot(!anyDuplicated(panel[c("tin", "year")]),
          all(complete.cases(panel[variables])),
          all(is.finite(panel$log_rpw)), all(is.finite(panel$log_emp)),
          all(is.finite(panel$ln_dist_krasnodar)),
          all(is.finite(panel$settl_population) & panel$settl_population >= 0))
panel$log_population <- log1p(panel$settl_population)
panel$period <- factor(panel$year)
post_years <- levels(panel$period)[-1L]
sector_terms <- paste0("auto_year_", post_years)
for (year in post_years) {
  panel[[paste0("auto_year_", year)]] <- panel$auto * (panel$period == year)
}

repeated_firms <- function(d) {
  counts <- table(d$tin)
  d[counts[d$tin] >= 2L, ]
}

# Вычитание средних по фирмам даёт те же наклоны, что и МНК с индикаторами ИНН.
estimate <- function(formula, d, firm_fe = FALSE, cluster = "tin") {
  y <- d$log_rpw
  X <- model.matrix(formula, d)
  absorbed <- 0L
  if (firm_fe) {
    X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
    groups <- match(d$tin, unique(d$tin))
    sizes <- tabulate(groups)
    absorbed <- length(sizes)
    means <- rowsum(cbind(y, X), groups, reorder = FALSE) / sizes
    centered <- cbind(y, X) - means[groups, ]
    y <- centered[, 1L]
    X <- centered[, -1L, drop = FALSE]
  }
  fit <- lm.fit(X, y)
  n <- nrow(X)
  k <- fit$rank + absorbed
  g <- length(unique(d[[cluster]]))
  stopifnot(n == nrow(d), fit$rank == ncol(X), g > 1L, n > k)
  scores <- rowsum(X * fit$residuals, d[[cluster]], reorder = FALSE)
  bread <- solve(crossprod(X))
  vcov <- (g / (g - 1)) * ((n - 1) / (n - k)) * bread %*% crossprod(scores) %*% bread
  beta <- fit$coefficients
  se <- sqrt(diag(vcov))
  critical <- qt(.975, g - 1)
  coefficients <- data.frame(
    term = names(beta), estimate = unname(beta), se_cluster = unname(se),
    conf_low = unname(beta - critical * se), conf_high = unname(beta + critical * se),
    p_value = unname(2 * pt(abs(beta / se), g - 1, lower.tail = FALSE))
  )
  sse <- sum(fit$residuals^2)
  list(beta = beta, vcov = vcov, coefficients = coefficients,
       n = n, firms = length(unique(d$tin)), cluster = cluster, clusters = g,
       r2 = 1 - sse / sum((d$log_rpw - mean(d$log_rpw))^2),
       within_r2 = if (firm_fe) 1 - sse / sum(y^2) else NA_real_)
}

wald <- function(fit, test, pattern, equal = FALSE) {
  idx <- grep(pattern, names(fit$beta))
  contrast <- diag(length(idx))
  if (equal) contrast <- diff(contrast)
  delta <- drop(contrast %*% fit$beta[idx])
  V <- contrast %*% fit$vcov[idx, idx, drop = FALSE] %*% t(contrast)
  df_num <- nrow(contrast)
  df_den <- fit$clusters - 1L
  F <- drop(crossprod(delta, solve(V, delta))) / df_num
  data.frame(test, F, df_num, df_den, p_value = pf(F, df_num, df_den, lower.tail = FALSE))
}

main <- repeated_firms(panel)
counts <- table(main$tin)
balanced <- main[counts[main$tin] == nlevels(main$period), ]
sector_firms <- table(unique(main[c("tin", "auto")])$tin)
sector <- main[sector_firms[main$tin] == 1L, ]
places <- table(unique(sector[c("tin", "settlement_id", "ln_dist_krasnodar")])$tin)
geography <- sector[places[sector$tin] == 1L, ]
trimmed_geo <- repeated_firms(geography[geography$outlier_1_99 == 0L, ])
trimmed_main <- repeated_firms(main[main$outlier_1_99 == 0L, ])

prev <- seq_len(nrow(panel) - 1L)
next_row <- prev + 1L
adjacent <- panel$tin[next_row] == panel$tin[prev] &
  panel$year[next_row] == panel$year[prev] + 1L &
  panel$auto[next_row] == panel$auto[prev]
prev <- prev[adjacent]
next_row <- next_row[adjacent]
fd <- panel[next_row, c("tin", "period", "log_rpw", "log_emp", "small")]
fd$period <- droplevels(fd$period)
fd[c("log_rpw", "log_emp", "small")] <-
  fd[c("log_rpw", "log_emp", "small")] - panel[prev, c("log_rpw", "log_emp", "small")]

geo_formula <- ~ log_emp + small + period + ln_dist_krasnodar * auto
sector_formula <- reformulate(c("log_emp", "small", "period", sector_terms))
# Явные индикаторы после 2018 года убирают поглощённые фирмами столбцы.
for (year in post_years) {
  geography[[paste0("retail_gradient_", year)]] <-
    geography$ln_dist_krasnodar * (geography$year == as.integer(year))
  geography[[paste0("sector_gradient_", year)]] <-
    geography[[paste0("retail_gradient_", year)]] * geography$auto
}
dynamic_geo_formula <- reformulate(c(
  "log_emp", "small", "period", sector_terms,
  paste0("retail_gradient_", post_years), paste0("sector_gradient_", post_years)
))

models <- list(
  pooled = estimate(~ log_emp + small + ln_dist_krasnodar * auto, main,
                    cluster = "settlement_id"),
  year_fe = estimate(geo_formula, main, cluster = "settlement_id"),
  firm_fe = estimate(~ log_emp + small, main, firm_fe = TRUE),
  two_way_fe = estimate(~ log_emp + small + period, main, firm_fe = TRUE),
  two_way_current_distance = estimate(~ log_emp + small + period + ln_dist_krasnodar,
                                      main, firm_fe = TRUE),
  first_differences = estimate(~ 0 + period + log_emp + small, fd),
  sector_year_fe = estimate(sector_formula, sector, firm_fe = TRUE),
  distance_year_fe = estimate(dynamic_geo_formula, geography, firm_fe = TRUE,
                              cluster = "settlement_id"),
  distance_year_outside = estimate(dynamic_geo_formula, subset(geography, in_center == 0L),
                                   firm_fe = TRUE, cluster = "settlement_id"),
  two_way_balanced = estimate(~ log_emp + small + period, balanced, firm_fe = TRUE),
  two_way_trimmed = estimate(~ log_emp + small + period, trimmed_main, firm_fe = TRUE),
  year_fe_trimmed = estimate(geo_formula, trimmed_geo, cluster = "settlement_id")
)

results <- do.call(rbind, lapply(names(models), function(name) {
  m <- models[[name]]
  coefficients <- m$coefficients
  distance_terms <- c("ln_dist_krasnodar", "ln_dist_krasnodar:auto")
  if (all(distance_terms %in% names(m$beta))) {
    estimate_auto <- sum(m$beta[distance_terms])
    idx <- match(distance_terms, names(m$beta))
    se_auto <- sqrt(sum(m$vcov[idx, idx]))
    critical <- qt(.975, m$clusters - 1L)
    coefficients <- rbind(coefficients, data.frame(
      term = "distance_slope_auto", estimate = estimate_auto, se_cluster = se_auto,
      conf_low = estimate_auto - critical * se_auto, conf_high = estimate_auto + critical * se_auto,
      p_value = 2 * pt(abs(estimate_auto / se_auto), m$clusters - 1L, lower.tail = FALSE)
    ))
  }
  data.frame(model = name, observations = m$n, firms = m$firms,
             cluster = m$cluster, clusters = m$clusters, coefficients)
}))
tests <- rbind(
  wald(models$two_way_fe, "common_years", "^period"),
  wald(models$two_way_balanced, "common_years_balanced", "^period"),
  wald(models$two_way_trimmed, "common_years_trimmed", "^period"),
  wald(models$first_differences, "equal_annual_changes", "^period", equal = TRUE),
  wald(models$sector_year_fe, "sector_year", "^auto_year_"),
  wald(models$distance_year_fe, "retail_gradient_changes", "^retail_gradient_"),
  wald(models$distance_year_fe, "sector_gradient_difference_changes", "^sector_gradient_"),
  wald(models$distance_year_outside, "retail_gradient_changes_outside", "^retail_gradient_"),
  wald(models$distance_year_outside, "sector_gradient_difference_changes_outside", "^sector_gradient_")
)
# Описательный разброс оценённых уровней фирм после учёта общих годовых сдвигов.
fit <- models$two_way_fe
design <- model.matrix(~ log_emp + small + period, main)
firm_levels <- tapply(main$log_rpw - drop(design[, names(fit$beta)] %*% fit$beta),
                     main$tin, mean)
quartiles <- quantile(firm_levels - mean(firm_levels), c(.25, .75))

# Печатные таблицы с оценкой и кластерной стандартной ошибкой в каждой ячейке.
number <- function(x, digits = 3L) {
  formatC(x, digits = digits, format = "f", decimal.mark = ",")
}

coefficient <- function(model, term) {
  row <- results[results$model == model & results$term == term, ]
  if (nrow(row) == 0L) return("—")
  stars <- strrep("★", sum(row$p_value < c(.10, .05, .01)))
  paste0(number(row$estimate), stars, " (", number(row$se_cluster), ")")
}

p_values <- function(names) {
  values <- tests$p_value[match(names, tests$test)]
  ifelse(is.na(values), "—", ifelse(values < 0.001, "< 0,001", number(values, 4L)))
}

html_row <- function(label, values, heading = FALSE) {
  label <- gsub("<", "&lt;", label, fixed = TRUE)
  values <- gsub("<", "&lt;", values, fixed = TRUE)
  label_scope <- if (heading) "col" else "row"
  cells <- if (heading) paste0("<th scope='col'>", values, "</th>") else paste0("<td>", values, "</td>")
  paste0("<tr><th scope='", label_scope, "'>", label, "</th>", paste(cells, collapse = ""), "</tr>")
}

control_sets <- list(
  "A" = log_rpw ~ ln_dist_krasnodar + period,
  "B" = log_rpw ~ ln_dist_krasnodar + auto + period,
  "C" = log_rpw ~ ln_dist_krasnodar * auto + period,
  "D" = log_rpw ~ ln_dist_krasnodar * auto + period + log_emp + small,
  "E" = log_rpw ~ ln_dist_krasnodar * auto + period + log_emp + small + log_population,
  "F" = log_rpw ~ ln_dist_krasnodar * auto + period + small + log_population
)
geo_models <- lapply(control_sets, fixest::feols, data = main, vcov = ~ settlement_id)
html_etable <- function(fits, headers) {
  etable <- fixest::etable(
    fits, tex = FALSE, depvar = FALSE, fitstat = ~ n + r2 + ar2,
    digits = "r3", digits.stats = "r3", se.below = FALSE,
    signif.code = c("***" = .01, "**" = .05, "*" = .10),
    dict = c("(Intercept)" = "Константа", ln_dist_krasnodar = "Расстояние (лог.)",
             auto = "Автосервис", log_emp = "ln(работники)", small = "Малое предприятие",
             log_population = "ln(1 + население пункта)", nearest_center = "Зона центра",
             lag_log_rpw = "ln(выручка на работника годом ранее)",
             setNames(post_years, paste0("period", post_years)))
  )
  labels <- trimws(etable[[1L]])
  rows <- !grepl("^_+$|^S[.]E[.]:|^Fixed-Effects:$", labels)
  terms <- labels[rows]
  terms <- sub("^R2$", "R²", terms)
  terms <- sub("Adj. R2", "Скорректированный R²", terms, fixed = TRUE)
  terms <- sub("^Observations$", "Наблюдения", terms)
  terms <- sub(" x ", " × ", terms, fixed = TRUE)
  terms <- sub("^period-Автосервис$", "Год × отрасль", terms)
  terms <- sub("^period-Зона центра$", "Год × зона центра", terms)
  cells <- trimws(as.matrix(etable[rows, -1L, drop = FALSE]))
  cells <- gsub(".", ",", cells, fixed = TRUE)
  cells[cells == ""] <- "—"
  cells[terms == "Наблюдения", ] <- format(vapply(fits, nobs, numeric(1L)), big.mark = " ")
  cells[cells == "Yes"] <- "Да"
  cells[cells == "No"] <- "Нет"
  stopifnot(ncol(cells) == length(headers), all(c("R²", "Скорректированный R²") %in% terms))
  c("<div class='table-wrap'><table><thead>",
    html_row("Переменная", headers, heading = TRUE), "</thead><tbody>",
    vapply(seq_len(nrow(cells)), function(i) html_row(terms[i], cells[i, ]),
           character(1L)), "</tbody></table></div>")
}
geo_control_table <- html_etable(
  geo_models, c("A · Расстояние", "B · + Отрасль", "C · + Взаимодействие",
                "D · + Размер и занятость", "E · + Население", "F · − Занятость")
)

# В этих моделях расстояние определяется различиями между пунктами внутри зоны.
geo_fixed_effects <- c(list("E" = geo_models$E), lapply(list(
  "G" = log_rpw ~ ln_dist_krasnodar + ln_dist_krasnodar:auto + log_emp + small +
    log_population | period^auto,
  "H" = log_rpw ~ ln_dist_krasnodar + ln_dist_krasnodar:auto + log_emp + small +
    log_population | period^auto + nearest_center,
  "I" = log_rpw ~ ln_dist_krasnodar + ln_dist_krasnodar:auto + log_emp + small +
    log_population | period^auto + period^nearest_center
), fixest::feols, data = main, vcov = ~ settlement_id))
geo_fixed_table <- html_etable(
  geo_fixed_effects, c("E · Год и отрасль", "G · Год × отрасль",
                       "H · + Зона центра", "I · + Год × зона центра")
)
zone_model <- geo_fixed_effects$H
zone_distance <- fixest::coeftable(zone_model)["ln_dist_krasnodar", ]
zone_interaction <- fixest::coeftable(zone_model)["ln_dist_krasnodar:auto", ]
zone_auto <- unname(zone_distance[1L] + zone_interaction[1L])
geo_r2 <- vapply(geo_models, function(m) fixest::fitstat(m, "r2", simplify = TRUE), numeric(1L))
geo_interactions <- vapply(geo_models[c("C", "D", "E", "F")], function(m) {
  unname(coef(m)["ln_dist_krasnodar:auto"])
}, numeric(1L))
geo_interaction_p <- vapply(geo_models[c("C", "D", "E", "F")], function(m) {
  unname(fixest::coeftable(m)["ln_dist_krasnodar:auto", 4L])
}, numeric(1L))
stopifnot(all(vapply(geo_models, nobs, numeric(1L)) == nrow(main)),
          all(vapply(geo_fixed_effects, nobs, numeric(1L)) == nrow(main)),
          all(vapply(geo_fixed_effects, function(m) {
            all(c("ln_dist_krasnodar", "ln_dist_krasnodar:auto") %in% names(coef(m)))
          }, logical(1L))),
          isTRUE(all.equal(unname(geo_r2["D"]), models$year_fe$r2)),
          isTRUE(all.equal(unname(coef(geo_models$D)["ln_dist_krasnodar:auto"]),
                           unname(models$year_fe$beta["ln_dist_krasnodar:auto"]))))

# Статические аналоги модели E с теми же регрессорами и зависимой переменной.
static_formula <- update(control_sets$E, . ~ . - period)
pooled_e <- fixest::feols(static_formula, main, vcov = ~ settlement_id)
cross_section_e <- fixest::feols(static_formula, subset(main, year == 2023L),
                                vcov = ~ settlement_id)
stopifnot(nobs(pooled_e) == nobs(geo_models$E),
          models$firm_fe$n == nobs(pooled_e), models$two_way_fe$n == nobs(pooled_e))
r2_comparison <- data.frame(
  model = c("Объединённый МНК без FE", "FE года (модель E)", "FE фирмы",
            "FE фирмы и года", "Срез 2023 года без FE"),
  n = c(nobs(pooled_e), nobs(geo_models$E), models$firm_fe$n, models$two_way_fe$n,
        nobs(cross_section_e)),
  r2 = c(fixest::r2(pooled_e, "r2"), geo_r2["E"], models$firm_fe$r2,
         models$two_way_fe$r2, fixest::r2(cross_section_e, "r2")),
  within = c(NA_real_, NA_real_, models$firm_fe$within_r2, models$two_way_fe$within_r2, NA_real_)
)
r2_table <- c("<div class='table-wrap'><table><thead>",
  html_row("Модель", c("Наблюдения", "Общий R²", "Within R²"), heading = TRUE),
  "</thead><tbody>",
  vapply(seq_len(nrow(r2_comparison)), function(i) {
    item <- r2_comparison[i, ]
    html_row(item$model, c(format(item$n, big.mark = " "), number(item$r2, 4L),
                          if (is.na(item$within)) "—" else number(item$within, 4L)))
  }, character(1L)), "</tbody></table></div>")

# Пять блоков по ИНН. Все наблюдения фирмы попадают в один блок.
validation_formulas <- list(
  "Модель E" = control_sets$E,
  "E + зоны центров" = update(control_sets$E, . ~ . + nearest_center),
  "E + гибкая связь с расстоянием" =
    log_rpw ~ splines::ns(ln_dist_krasnodar, df = 3) * auto + period +
      log_emp + small + log_population,
  "Гибкое расстояние + зоны" =
    log_rpw ~ splines::ns(ln_dist_krasnodar, df = 3) * auto + period +
      log_emp + small + log_population + nearest_center,
  "Гибкое расстояние и население + зоны" =
    log_rpw ~ splines::ns(ln_dist_krasnodar, df = 3) * auto + period +
      log_emp + small + splines::ns(log_population, df = 3) + nearest_center
)
firms <- unique(main$tin)
set.seed(20261209)
fold <- sample(rep_len(seq_len(5L), length(firms)))[match(main$tin, firms)]
score_model <- function(formula) {
  predicted <- rep(NA_real_, nrow(main))
  for (block in sort(unique(fold))) {
    holdout <- fold == block
    fit <- lm(formula, main[!holdout, ])
    predicted[holdout] <- predict(fit, main[holdout, ])
  }
  stopifnot(all(is.finite(predicted)))
  full_fit <- summary(lm(formula, main))
  c(r2 = full_fit$r.squared, adjusted = full_fit$adj.r.squared,
    validation = 1 - sum((main$log_rpw - predicted)^2) /
      sum((main$log_rpw - mean(main$log_rpw))^2))
}
validation <- vapply(validation_formulas, score_model, numeric(3L))
stopifnot(isTRUE(all.equal(unname(validation["r2", 1L]), unname(geo_r2["E"]))))
validation_table <- c("<div class='table-wrap'><table><thead>",
  html_row("Модель", c("Общий R²", "Скорректированный R²", "R² на отложенных фирмах"),
           heading = TRUE), "</thead><tbody>",
  vapply(seq_len(ncol(validation)), function(i) {
    html_row(colnames(validation)[i], number(validation[, i], 4L))
  }, character(1L)), "</tbody></table></div>")

# Признаки берём из предыдущего календарного года, чтобы их можно было использовать для прогноза.
lag_panel <- panel[prev, ]
lag_panel$lag_log_rpw <- lag_panel$log_rpw
lag_panel[c("log_rpw", "year", "period")] <- panel[next_row, c("log_rpw", "year", "period")]
lag_panel$period <- droplevels(lag_panel$period)
lag_formulas <- list(
  "L0 · География, без лага" = control_sets$E,
  "L1 · Лаг, без географии" = log_rpw ~ lag_log_rpw + auto + period + log_emp + small,
  "L2 · Лаг и география" = update(control_sets$E, . ~ . + lag_log_rpw),
  "L3 · Лаг, география и зоны" = update(control_sets$E, . ~ . + lag_log_rpw + nearest_center)
)
lag_models <- lapply(lag_formulas, fixest::feols, data = lag_panel, vcov = ~ settlement_id)
lag_table <- html_etable(lag_models, names(lag_formulas))
lag_model <- lag_models[[3L]]
lag_beta <- coef(lag_model)[["lag_log_rpw"]]

train_lag <- subset(lag_panel, year < 2023L)
test_lag <- subset(lag_panel, year == 2023L)
lag_predictions <- lapply(lag_formulas, function(formula) {
  forecast_formula <- update(formula, . ~ . - period + year)
  predict(lm(forecast_formula, train_lag), newdata = test_lag)
})
lag_predictions[["Прошлогодний уровень фирмы"]] <- test_lag$lag_log_rpw
stopifnot(all(vapply(lag_models, nobs, numeric(1L)) == nrow(lag_panel)),
          all(train_lag$year < min(test_lag$year)),
          all(vapply(lag_predictions, function(x) all(is.finite(x)), logical(1L))))
lag_forecast <- vapply(lag_predictions, function(predicted) {
  sse <- sum((test_lag$log_rpw - predicted)^2)
  c(r2 = 1 - sse / sum((test_lag$log_rpw - mean(test_lag$log_rpw))^2),
    rmse = sqrt(sse / nrow(test_lag)))
}, numeric(2L))
lag_forecast_table <- c("<div class='table-wrap'><table><thead>",
  html_row("Прогноз", c("R² на 2023 год", "RMSE, лог. ед."), heading = TRUE), "</thead><tbody>",
  vapply(colnames(lag_forecast), function(label) {
    html_row(label, number(lag_forecast[, label], 3L))
  }, character(1L)), "</tbody></table></div>")

regression_table <- function(columns, terms, firm_fe, year_fe, extra = list()) {
  ids <- unname(columns)
  stats <- function(key) vapply(models[ids], function(m) m[[key]], numeric(1L))
  table_rows <- lapply(terms, function(term) vapply(ids, coefficient, character(1L), term = term))
  table_rows <- c(table_rows, list(
    "Эффекты фирмы" = firm_fe,
    "Эффекты года" = year_fe,
    "Наблюдения" = stats("n"),
    "Фирмы" = stats("firms"),
    "Кластеризация" = ifelse(vapply(models[ids], `[[`, character(1L), "cluster") == "tin",
                             "Фирма", "Нас. пункт"),
    "Число кластеров" = stats("clusters"),
    "R²" = number(stats("r2")),
    "Within R²" = ifelse(is.na(stats("within_r2")), "—", number(stats("within_r2")))
  ), extra)
  c("<div class='table-wrap'><table><thead>",
    html_row("Переменная", names(columns), heading = TRUE), "</thead><tbody>",
    vapply(seq_along(table_rows), function(i) html_row(names(table_rows)[i], table_rows[[i]]),
           character(1L)), "</tbody></table></div>")
}

controls <- c("ln(работники)" = "log_emp", "Малое предприятие" = "small")
distance <- c("Расстояние (лог.)" = "ln_dist_krasnodar", "Автосервис" = "auto",
              "Расстояние × автосервис" = "ln_dist_krasnodar:auto",
              "Наклон расстояния в автосервисе" = "distance_slope_auto")
years <- setNames(paste0("period", post_years), post_years)
interactions <- function(label, prefix) {
  setNames(paste0(prefix, post_years), paste(label, post_years, sep = " × "))
}
yes <- "Да"
no <- "Нет"

main_table <- regression_table(
  c("(1) МНК" = "pooled", "(2) FE года" = "year_fe", "(3) FE фирмы" = "firm_fe",
    "(4) FE фирмы и года" = "two_way_fe", "(5) Первые разности" = "first_differences"),
  c(distance, controls, years, "Константа" = "(Intercept)"),
  c(no, no, yes, yes, "Устранены разностями"), c(no, yes, no, yes, "По переходам"),
  list("p совместного теста годовых эффектов" = p_values(c(NA, NA, NA, "common_years", NA)),
       "p теста равенства годовых приростов" = p_values(c(NA, NA, NA, NA, "equal_annual_changes")))
)
extensions_table <- regression_table(
  c("(6) Отрасль × год" = "sector_year_fe", "(7) Расстояние × отрасль × год" = "distance_year_fe",
    "(8) Как (7), вне центров" = "distance_year_outside"),
  c(controls, years, interactions("Автосервис", "auto_year_"),
    interactions("Расстояние", "retail_gradient_"),
    interactions("Расстояние × автосервис", "sector_gradient_")),
  rep(yes, 3L), rep(yes, 3L),
  list("p теста отрасль × год в (6)" = p_values(c("sector_year", NA, NA)),
       "p теста расстояние × год в рознице" = p_values(c(NA, "retail_gradient_changes",
                                                       "retail_gradient_changes_outside")),
       "p теста тройных взаимодействий" = p_values(c(NA, "sector_gradient_difference_changes",
                                                     "sector_gradient_difference_changes_outside")))
)
robustness_table <- regression_table(
  c("(9) FE, панель без пропусков" = "two_way_balanced",
    "(10) FE, без хвостов" = "two_way_trimmed",
    "(11) FE, текущее расстояние" = "two_way_current_distance",
    "(12) FE года, без хвостов" = "year_fe_trimmed"),
  c("Расстояние (лог.)" = "ln_dist_krasnodar",
    "Расстояние × автосервис" = "ln_dist_krasnodar:auto",
    "2020" = "period2020", "2023" = "period2023"),
  c(yes, yes, yes, no), rep(yes, 4L),
  list("p совместного теста годовых эффектов" =
         p_values(c("common_years_balanced", "common_years_trimmed", NA, NA)))
)

# Сопоставление двух фиксированных расстояний по коэффициентам модели (2).
near_km <- 10
far_km <- 50
distance_change <- log1p(far_km) - log1p(near_km)
distance_terms <- c("ln_dist_krasnodar", "distance_slope_auto", "ln_dist_krasnodar:auto")
comparison <- subset(results, model == "year_fe")
comparison <- comparison[match(distance_terms, comparison$term), ]
percent <- function(x) paste0(number(100 * expm1(distance_change * x), 1L), "%")
comparison_rows <- vapply(seq_len(nrow(comparison)), function(i) {
  label <- c("Продуктовая розница", "Автосервис", "Отношение двух множителей")[i]
  html_row(label, c(number(comparison$estimate[i]), percent(comparison$estimate[i]),
                    paste0(percent(comparison$conf_low[i]), " … ", percent(comparison$conf_high[i]))))
}, character(1L))

lag_distance_terms <- c("ln_dist_krasnodar", "ln_dist_krasnodar:auto")
lag_distance_table <- c("<div class='table-wrap'><table><thead>",
  html_row("Отрасль", c("Разница для 50 км против 10 км", "95%-й ДИ"), heading = TRUE),
  "</thead><tbody>",
  vapply(c("Продуктовая розница", "Автосервис"), function(label) {
    contrast <- c(1, as.integer(label == "Автосервис"))
    slope <- sum(contrast * coef(lag_model)[lag_distance_terms])
    se <- sqrt(drop(crossprod(contrast, vcov(lag_model)[lag_distance_terms, lag_distance_terms] %*% contrast)))
    critical <- qt(.975, length(unique(lag_panel$settlement_id)) - 1L)
    html_row(label, c(percent(slope), paste(percent(slope + c(-1, 1) * critical * se), collapse = " … ")))
  }, character(1L)), "</tbody></table></div>")

stopifnot(all(is.finite(results$estimate)), !anyDuplicated(results[c("model", "term")]),
          all(tests$p_value >= 0 & tests$p_value <= 1),
          all(is.finite(comparison$estimate)), nrow(comparison) == 3L,
          isTRUE(all.equal(comparison$estimate[1L] + comparison$estimate[3L],
                           comparison$estimate[2L])))

writeLines(c(
  "<!doctype html>",
  "<html lang='ru'><head><meta charset='utf-8'>",
  "<meta name='viewport' content='width=device-width, initial-scale=1'>",
  "<title>Расстояние до Краснодара и доход на работника</title>",
  "<style>",
  "body{margin:0;background:#f5f7fa;color:#17233a;font:16px/1.6 system-ui,sans-serif}",
  "main{max-width:1120px;margin:0 auto;padding:36px 22px 56px}",
  "h1,h2,h3{line-height:1.2;color:#142747} h1{font-size:clamp(2rem,4vw,3rem);margin:.35em 0}",
  "h2{font-size:1.55rem;margin:0 0 .65em} h3{margin:1.3em 0 .55em} p{max-width:88ch}",
  "section{margin-top:24px;padding:24px;background:white;border:1px solid #dce4ef;border-radius:12px}",
  "nav{display:flex;flex-wrap:wrap;gap:12px 22px} a{color:#145487;text-underline-offset:3px}",
  ".table-wrap{overflow-x:auto;margin:14px 0} table{width:100%;border-collapse:collapse;font-size:.92rem}",
  "th,td{padding:9px 12px;border-bottom:1px solid #dce4ef;text-align:right;white-space:nowrap}",
  "th:first-child{text-align:left;white-space:normal;min-width:13rem}",
  "thead{background:#e8eff8} tbody tr:nth-child(even){background:#f6f8fb}",
  "td{font-variant-numeric:tabular-nums} .note{font-size:.92rem;color:#374861}",
  "code{font-size:.92em;overflow-wrap:anywhere} @media print{body{background:white} main{max-width:none;padding:0}",
  "section{border:0;padding:0}.table-wrap{overflow:visible} tr{break-inside:avoid} th,td{padding:4px;font-size:9pt}}",
  "</style></head><body><main>",
  "<header><h1>Расстояние до Краснодара и доход на работника</h1>",
  "<p>Продуктовая розница и автосервис Краснодарского края · 2018–2023</p>",
  "<nav aria-label='Разделы отчёта'><a href='#lag-models'>Прошлогодняя выручка и география</a><a href='#r2'>Сравнение R²</a><a href='#validation'>Проверка расширений</a><a href='#controls'>Сравнение регрессоров</a><a href='#distance-fe'>Расстояние и FE</a><a href='#distance'>Пример с расстоянием</a><a href='#main-models'>Панельные модели</a><a href='#extensions'>Взаимодействия</a><a href='#robustness'>Проверки устойчивости</a></nav></header>",
  "<section id='lag-models'><h2>Прошлогодняя выручка и география</h2>",
  paste0("<p>Зависимая переменная — логарифм номинальной выручки на работника в текущем году. Все признаки фирмы и её местоположения взяты за предыдущий год. Во всех четырёх моделях используются одни и те же ",
         format(nrow(lag_panel), big.mark = " "), " пары соседних лет по ",
         format(length(unique(lag_panel$tin)), big.mark = " "),
         " фирмам со стабильной отраслью в пределах пары. Для годовых эффектов базовый год — 2019.</p>"),
  lag_table,
  "<p class='note'>Таблица сформирована через <code>fixest::etable()</code>. В скобках стандартные ошибки с кластеризацией по прошлогоднему населённому пункту. * p &lt; 0,10, ** p &lt; 0,05, *** p &lt; 0,01. География включает ln(1 + км до Краснодара), его взаимодействие с отраслью и ln(1 + население пункта). L3 добавляет индикаторы зон ближайшего центра.</p>",
  "<p>Основной прирост R² даёт прошлогодняя выручка. После её учёта география и зоны добавляют мало к подгонке. Сравнение L0 и L2 показывает, насколько уменьшаются наклоны по расстоянию при одинаковом прошлогоднем уровне выручки.</p>",
  paste0("<p>В L2 повышение прошлогодней выручки на работника на 10% связано с повышением текущей на ",
         number(100 * expm1(lag_beta * log1p(.1)), 1L),
         "% при одинаковой отрасли, географии, размере, численности и текущем годе.</p>"),
  "<h3>Как читать расстояние в L2</h3>",
  "<p>Сравниваем фирмы, которые в прошлом году находились в 50 и 10 км от Краснодара и имели одинаковую выручку на работника, численность, категорию размера и население пункта. Оценки отражают условные связи с текущей выручкой на работника.</p>",
  lag_distance_table,
  "<h3>Прогноз на 2023 год</h3>",
  paste0("<p>Обучение на ", format(nrow(train_lag), big.mark = " "),
         " наблюдениях за 2019–2022 годы, проверка на ", nrow(test_lag),
         " фирмах в 2023 году. В прогнозных версиях годовые индикаторы заменены линейным временным трендом, оценённым по данным до 2023 года. Признаки для прогноза взяты из записей за 2022 год.</p>"),
  lag_forecast_table,
  "<p>Географические переменные практически не меняют точность прогноза при наличии лага. На этом отложенном году наименьшая ошибка у простого прогноза на уровне прошлого года.</p>",
  "<p class='note'>R² рассчитан относительно разброса логарифма выручки на работника в выборке 2023 года. RMSE измеряет ошибку в логарифмах. Простой ориентир использует значение той же фирмы за 2022 год. Проверка охватывает один год и фирмы с доступной историей.</p></section>",
  "<section id='r2'><h2>Панельные и статические модели по R²</h2>",
  "<p>Во всех строках зависимая переменная — логарифм номинального дохода на работника. Первые четыре модели оценены на одной выборке за 2018–2023 годы. Объединённый МНК использует ровно те же регрессоры, что и модель E, кроме индикаторов года. В срезе оставлены наблюдения этих фирм за 2023 год, поэтому его R² относится к разбросу дохода только в этом году.</p>",
  r2_table,
  paste0("<p>Годовые эффекты повышают общий R² модели E на ",
         number(100 * diff(r2_comparison$r2[1:2]), 2L),
         " п. п. При сравнении двух моделей с FE фирмы добавление годовых эффектов повышает общий R² на ",
         number(100 * diff(r2_comparison$r2[3:4]), 2L),
         " п. п., а within R² — с ", number(100 * r2_comparison$within[3L], 2L), "% до ",
         number(100 * r2_comparison$within[4L], 2L), "%.</p>"),
  "<p class='note'>Модели с FE фирмы включают численность работников и категорию размера. Их общий R² учитывает вклад отдельных базовых уровней фирм. Within R² измеряет подгонку по отклонениям от этих уровней. Все показатели рассчитаны на использованных для оценки данных. У первых разностей зависимая переменная — изменение логарифма дохода, поэтому их R² приведён отдельно в таблице 1.</p></section>",
  "<section id='validation'><h2>Улучшают ли модель E дополнительные географические признаки</h2>",
  "<p>На той же выборке проверены зоны ближайшего центра и нелинейные связи с расстоянием и населением. Для нелинейных связей использованы натуральные кубические сплайны с тремя степенями свободы. Расстояние взаимодействует с отраслью во всех пяти вариантах.</p>",
  validation_table,
  "<p>Зоны ближайшего центра дают практически ту же подгонку на отложенных фирмах. Более гибкие функции расстояния и населения увеличивают R² на данных оценки, а на отложенных фирмах показатель снижается. Для интерпретации связи расстояния с доходом модель E остаётся удобной основной спецификацией. Вариант с зонами можно использовать как проверку устойчивости.</p>",
  "<p class='note'>Пятикратная перекрёстная проверка разбивает выборку по ИНН. Для каждого блока модель обучается на четырёх других, затем строит прогнозы для всех наблюдений фирм отложенного блока. R² рассчитан по объединённым прогнозам. Проверка оценивает перенос на другие фирмы в наблюдаемых годах. Прогноз на будущие годы требует разбиения по времени.</p></section>",
  "<section id='controls'><h2>Как меняется оценка при добавлении регрессоров</h2>",
  "<p>Шесть моделей оценены на одних и тех же 5 611 наблюдениях за 1 346 фирмами. Во всех есть годовые эффекты. От A к E последовательно добавляются отрасль, взаимодействие с расстоянием, размер и занятость, затем население пункта. В F убрана занятость, поскольку численность входит в знаменатель дохода на работника.</p>",
  geo_control_table,
  paste0("<p>Разница наклонов между отраслями в C–F составляет от ",
         number(min(geo_interactions)), " до ", number(max(geo_interactions)),
         ". Максимальное p-значение этого взаимодействия среди четырёх моделей — ",
         formatC(max(geo_interaction_p), digits = 2L, format = "e", decimal.mark = ","), ". R² равен ",
         number(geo_r2["A"]), " в A, ", number(geo_r2["E"]),
         " в E и ", number(geo_r2["F"]), " после удаления занятости в F.</p>"),
  "<p class='note'>Таблица сформирована через <code>fixest::etable()</code>. Показаны все оценённые коэффициенты, включая годовые индикаторы относительно 2018 года. В скобках стандартные ошибки с кластеризацией по населённому пункту. * p &lt; 0,10, ** p &lt; 0,05, *** p &lt; 0,01. Для C–F строка взаимодействия показывает разницу наклонов автосервиса и розницы. Население входит как ln(1 + население), чтобы сохранить наблюдения с нулевым значением в справочнике. Скорректированный R² учитывает число регрессоров.</p></section>",
  "<section id='distance-fe'><h2>Как сохранить расстояние в модели с фиксированными эффектами</h2>",
  "<p>Основная спецификация для этого вопроса — H. Она учитывает отдельный годовой сдвиг для каждой отрасли и постоянные различия между тремя зонами, определёнными по ближайшему центру из Краснодара, Сочи и Новороссийска. Расстояние до Краснодара различается между населёнными пунктами внутри зоны. На этой вариации и оценивается коэффициент.</p>",
  geo_fixed_table,
  paste0("<p>В H наклон для розницы равен ", number(zone_distance[1L]),
         " (p = ", number(zone_distance[4L]), "), для автосервиса — ", number(zone_auto),
         ". Разница наклонов составляет ", number(zone_interaction[1L]),
         " (p &lt; 0,001) и почти не меняется в I, где эффекты зоны могут различаться по годам.</p>"),
  "<p class='note'>Все четыре колонки используют одну выборку и кластеризацию по населённому пункту. FE фирмы или населённого пункта поглощают расстояние для фирм со стабильным местом регистрации. Зональные FE учитывают постоянные различия между зонами, поэтому внутри них могут сохраняться ненаблюдаемые различия между фирмами. Если нужны именно FE фирмы, взаимодействия расстояния с годом показывают изменение географического разрыва относительно 2018 года. Эти оценки приведены в таблице 2.</p></section>",
  "<section id='distance'><h2>Как сравнить фирмы в 10 и 50 км от Краснодара</h2>",
  "<p>По модели D, соответствующей колонке (2) ниже, сравниваем фирмы одной отрасли и одного года с одинаковой численностью и категорией размера. В таблице показатель на 50 км выражен относительно показателя на 10 км.</p>",
  "<div class='table-wrap'><table><thead>",
  html_row("Сравнение", c("Коэффициент", "Разница для 50 км против 10 км", "95%-й ДИ"), heading = TRUE),
  "</thead><tbody>", comparison_rows, "</tbody></table></div>",
  paste0("<p><strong>Розница.</strong> На 50 км оценённый доход на работника выше на ",
         percent(comparison$estimate[1L]), ". Доверительный интервал включает ноль, поэтому знак связи для розницы остаётся неопределённым.</p>"),
  paste0("<p><strong>Автосервис.</strong> На 50 км оценённый доход на работника ниже на ",
         sub("^-", "", percent(comparison$estimate[2L])),
         ". Наклон для автосервиса получается сложением коэффициента расстояния для розницы и коэффициента взаимодействия: 0,033 − 0,118 ≈ −0,085.</p>"),
  "<p><strong>Разница между отраслями.</strong> Коэффициент −0,118 — разница наклонов по расстоянию между автосервисом и розницей. Для примера 10 и 50 км он означает, что множитель дохода «50 км / 10 км» в автосервисе на 16,6% меньше соответствующего множителя в рознице. В этой строке сравниваются относительные изменения, поэтому единица измерения — процент, а не процентный пункт.</p>",
  "<p class='note'>Расстояние задано как ln(1 + км). Для любой пары расстояний берём разницу логарифмов, умножаем на наклон β и применяем формулу <code>100 × [exp(β × ln((1 + d₂) / (1 + d₁))) − 1]</code>. Проценты переведены из условного среднего логарифма. Это сравнение фирм по месту регистрации при фиксированных контролях. Причинная трактовка потребовала бы дополнительных предпосылок о выборе места регистрации.</p>",
  "<p class='note'>Фиксированные эффекты фирмы в колонках (3) и (4) поглощают постоянное расстояние. Проверка (11) использует только изменения расстояния внутри фирм. Таких фирм 26, а 95%-й интервал общего наклона включает ноль. Поэтому для межфирменного сравнения здесь используется колонка (2).</p></section>",
  "<section id='main-models'><h2>Таблица 1. Основные регрессии</h2>",
  "<p>Зависимая переменная — логарифм номинального дохода на работника. В колонке (5) взята его первая разность.</p>",
  main_table,
  "<p class='note'>В скобках кластерные стандартные ошибки CR1. ★ p &lt; 0,10, ★★ p &lt; 0,05, ★★★ p &lt; 0,01. FE означает фиксированные эффекты. Годовые коэффициенты в (2) и (4) отсчитываются от 2018 года. В (5) строки годов показывают изменение к предыдущему году, остальные регрессоры взяты в разностях. Общий R² рассчитан для зависимой переменной каждой модели. Within R² использует вариацию внутри фирм.</p>",
  paste0("<p class='note'>Центральная половина оценённых эффектов фирм в (4) лежит между ",
         number(quartiles[1L]), " и ", number(quartiles[2L]),
         " логарифмической единицы относительно среднего эффекта. Разброс включает ошибку оценки отдельных эффектов.</p></section>"),
  "<section id='extensions'><h2>Таблица 2. Отраслевые и географические взаимодействия</h2>",
  extensions_table,
  "<p class='note'>База взаимодействий — розница и 2018 год. В (6) отрасль фирмы постоянна. В (7) и (8) постоянны отрасль, населённый пункт и расстояние. В (8) исключены Краснодар, Сочи и Новороссийск. Нижние строки содержат p-значения совместных кластерных тестов Вальда.</p>",
  "<p>По всей выборке со стабильной локацией связь расстояния с доходом различается по годам и отраслям. Вне трёх крупных городов совместный тест тройных взаимодействий даёт p = 0,586. Так что вывод о динамике отраслевого разрыва зависит от географии выборки.</p></section>",
  "<section id='robustness'><h2>Таблица 3. Проверки устойчивости</h2>",
  robustness_table,
  "<p class='note'>В (9) оставлены фирмы, наблюдаемые все шесть лет. В (10) и (12) исключены наблюдения за пределами 1-го и 99-го процентилей дохода на работника в своей паре «год × отрасль». В (12) оставлены фирмы со стабильной отраслью и локацией.</p></section>",
  "<section><h2>Данные и воспроизведение</h2>",
  "<p>Модели (1)–(4) используют общую выборку фирм, наблюдаемых хотя бы дважды. Модель (5) использует пары соседних календарных лет по одному ИНН и отрасли. При вычислении CR1 учитываются поглощённые эффекты фирмы. Источник — <a href='../data/krasnodar_panel_clean.rds'>очищенная панель</a>.</p>",
  "<p>Для пересборки нужен R с пакетом <code>fixest</code>. Команда из корня проекта — <code>Rscript scripts/regression_panel.R</code>. <a href='../scripts/regression_panel.R'>Скрипт расчёта</a> пересобирает этот HTML-файл.</p>",
  "</section></main></body></html>"
), "docs/regression_panel_RU.html")
