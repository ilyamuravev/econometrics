# Запуск из корня проекта: Rscript scripts/plot_nonlinear_relationships.R
# Вход — выборка регрессии за 2023 год. Достаточно базового R.

d <- read.csv("data/krasnodar_2023_regression.csv", stringsAsFactors = FALSE)
d$income <- d$revenue / d$employees_count / 1e6
d$balance <- (d$revenue - d$expenditure) / d$employees_count / 1e6
d <- d[is.finite(d$ln_settl_pop) & complete.cases(d[c(
  "income", "balance", "auto", "small", "dist_krasnodar", "road_krasnodar",
  "dist_nearest", "dist_sochi", "dist_novorossiysk", "settlement_id"
)]), ]
stopifnot(nrow(d) > 0, !anyDuplicated(d$tin), all(d$income > 0),
          all(d$employees_count > 0), all(d$road_krasnodar >= 0),
          all(abs(d$income - d$rev_per_worker / 1e6) < 1e-8))
outside <- d[d$dist_nearest > 0, ]
limits <- quantile(outside$income, c(.01, .99))
trimmed <- outside[outside$income >= limits[1] & outside$income <= limits[2], ]

industries <- c("Продуктовая розница", "Автосервис")
distance_labels <- c(dist_krasnodar = "По прямой", road_krasnodar = "По дорогам")
colors <- c("#086D7B", "#A14925")
ink <- "#182B37"
muted <- "#4F626F"
grid_color <- "#DFE7EB"
base_fit <- y ~ x * (auto + small) + ln_settl_pop
spline_fit <- update(base_fit, . ~ . + z1 + z2 + auto:z1 + auto:z2)

fit_distance <- function(data, column, outcome, city_controls = FALSE, reference_basis = NULL) {
  data$x <- log1p(data[[column]])
  data$y <- data[[outcome]]
  # x и два столбца базиса образуют полный трёхмерный базис сплайна.
  basis <- if (is.null(reference_basis)) splines::ns(data$x, df = 3) else reference_basis
  z <- predict(basis, data$x)
  data$z1 <- z[, 1]
  data$z2 <- z[, 2]
  linear_formula <- base_fit
  smooth_formula <- spline_fit
  if (city_controls) {
    linear_formula <- update(linear_formula, . ~ . +
                               I(dist_krasnodar == 0) + I(dist_sochi == 0) + I(dist_novorossiysk == 0))
    smooth_formula <- update(smooth_formula, . ~ . +
                               I(dist_krasnodar == 0) + I(dist_sochi == 0) + I(dist_novorossiysk == 0))
  }
  linear <- lm(linear_formula, data = data)
  smooth <- lm(smooth_formula, data = data)
  X <- model.matrix(smooth)
  n <- nrow(X)
  k <- ncol(X)
  g <- length(unique(data$settlement_id))
  stopifnot(smooth$rank == k, g > 1, n > k)
  scores <- rowsum(X * residuals(smooth), data$settlement_id)
  bread <- solve(crossprod(X))
  V <- (g / (g - 1)) * ((n - 1) / (n - k)) * bread %*% crossprod(scores) %*% bread
  terms <- grep("z[12]", names(coef(smooth)), value = TRUE)
  beta <- coef(smooth)[terms]
  F_stat <- drop(crossprod(beta, solve(V[terms, terms], beta))) / length(terms)
  list(linear = linear, smooth = smooth, V = V, g = g, basis = basis,
       p = pf(F_stat, length(terms), g - 1, lower.tail = FALSE))
}

curve_distance <- function(fit, group, km) {
  new <- data.frame(x = log1p(c(km, 50)), auto = group, small = 0,
                    ln_settl_pop = median(outside$ln_settl_pop))
  z <- predict(fit$basis, new$x)
  new$z1 <- z[, 1]
  new$z2 <- z[, 2]
  X <- model.matrix(delete.response(terms(fit$smooth)), new)
  X <- sweep(X[-nrow(X), , drop = FALSE], 2, X[nrow(X), ], "-")
  estimate <- drop(X %*% coef(fit$smooth))
  margin <- qt(.975, fit$g - 1) * sqrt(pmax(0, rowSums((X %*% fit$V) * X)))
  linear <- predict(fit$linear, new)
  data.frame(km = km, smooth = estimate, low = estimate - margin,
             high = estimate + margin, linear = head(linear, -1) - tail(linear, 1))
}

panels <- list()
for (column in names(distance_labels)) {
  fit <- fit_distance(outside, column, "income")
  cat(sprintf("%s — совместный тест нелинейности: доходы p=%.3f, без 1%% с каждого края p=%.3f, с индикаторами трёх городов p=%.3f, доходы минус расходы p=%.3f\n",
              column, fit$p, fit_distance(trimmed, column, "income")$p,
              fit_distance(d, column, "income", city_controls = TRUE)$p,
              fit_distance(outside, column, "balance")$p))
  for (group in 0:1) {
    sub <- outside[outside$auto == group, ]
    km <- sort(unique(sub[[column]]))
    curve <- curve_distance(fit, group, sort(unique(c(seq(min(km), max(km), length.out = 250), 50))))
    panels[[length(panels) + 1L]] <- list(column = column, group = group, km = km, curve = curve)
    cat(industries[group + 1L], "—", nrow(sub), "фирм,",
        length(unique(sub$settlement_id)), "н. п.\n")
    print(round(curve_distance(fit, group, c(20, 50, 100, 150, 190)), 2), row.names = FALSE)
  }
}

open_plot <- function(path, height, layout, outer) {
  png(path, width = 1680, height = height, res = 156, type = "cairo", bg = "#FFFFFF")
  par(mfrow = layout, oma = outer, mar = c(3.2, 4.7, 2.05, 0.9),
      family = "sans", bty = "n", las = 1, tcl = -0.24, fg = muted,
      col.axis = muted, col.lab = ink, col.main = ink, cex.axis = .9)
}

draw_axes <- function(x, y, x_labels = x, y_labels = y) {
  abline(h = y, col = grid_color)
  axis(1, at = x, labels = x_labels)
  axis(2, at = y, labels = y_labels)
}

open_plot("figures/13_distance_nonlinearity.png", 1230, c(2, 2), c(3.8, 0.8, 5.2, 1.1))
ylim <- range(vapply(panels, function(p) range(p$curve$low, p$curve$high, p$curve$linear),
                     numeric(2)))
for (p in panels) {
  cv <- p$curve
  color <- colors[p$group + 1L]
  xlim <- c(0, max(outside[[p$column]]))
  plot(NA, xlim = xlim, ylim = ylim, axes = FALSE, xlab = "", ylab = "",
       main = paste(industries[p$group + 1L], "·", distance_labels[[p$column]]))
  draw_axes(seq(0, xlim[2], by = 50), pretty(ylim, n = 5))
  abline(h = 0, col = muted, lwd = 1)
  polygon(c(cv$km, rev(cv$km)), c(cv$low, rev(cv$high)),
          col = adjustcolor(color, alpha.f = .15), border = NA)
  lines(cv$km, cv$linear, col = "#52616C", lwd = 2, lty = 2)
  lines(cv$km, cv$smooth, col = color, lwd = 2.8)
  rug(p$km, col = adjustcolor(color, alpha.f = .55), ticksize = .033)
  mtext("Расстояние до Краснодара, км", side = 1, line = 2.05, cex = .84, col = ink)
  mtext("Относительно 50 км, млн руб.", side = 2, line = 3.15, las = 0, cex = .83, col = ink)
}
mtext("Как доход на работника связан с удалённостью", outer = TRUE,
      side = 3, at = .014, adj = 0, line = 3.5, font = 2, cex = 1.37, col = ink)
mtext(sprintf("Краснодарский край, 2023  ·  %d фирм вне Краснодара, Сочи и Новороссийска  ·  кривые для микропредприятий",
              nrow(outside)), outer = TRUE, side = 3, at = .014, adj = 0,
      line = 2.10, cex = .83, col = muted)
mtext("Сплошная — сплайн   ·   Пунктир — модель с log(1 + км)   ·   Полоса — поточечный 95% ДИ с кластеризацией",
      outer = TRUE, side = 1, at = .014, adj = 0, line = 1.95, cex = .83, col = ink)
mtext("Модели учитывают население и категорию МСП. Отметки вдоль оси показывают расстояния до населённых пунктов.",
      outer = TRUE, side = 1, at = .014, adj = 0, line = .52, cex = .78, col = muted)
dev.off()

# Начальная и очищенная модели используют одинаковый базис сплайна.
iqr_keep <- rep(TRUE, nrow(outside))
for (group in 0:1) {
  rows <- which(outside$auto == group)
  income <- outside$income[rows]
  q <- quantile(income, c(.25, .75))
  fences <- q + c(-1.5, 1.5) * diff(q)
  iqr_keep[rows] <- income >= fences[1] & income <= fences[2]
  cat(sprintf("IQR, %s: границы [%.2f, %.2f] млн руб., исключено %d из %d фирм\n",
              industries[group + 1L], fences[1], fences[2], sum(!iqr_keep[rows]), length(rows)))
}
iqr_data <- outside[iqr_keep, ]
stopifnot(all(table(iqr_data$auto) > 0), all(iqr_data$income > 0))

iqr_panels <- list()
for (column in names(distance_labels)) {
  original <- fit_distance(outside, column, "income")
  cleaned <- fit_distance(iqr_data, column, "income", reference_basis = original$basis)
  cat(sprintf("IQR, %s: совместный тест нелинейности p=%.3f\n", distance_labels[[column]], cleaned$p))
  for (group in 0:1) {
    p <- panels[[length(iqr_panels) + 1L]]
    km <- sort(unique(iqr_data[[column]][iqr_data$auto == group]))
    stopifnot(min(km) < 50, max(km) > 50)
    p$cleaned <- curve_distance(cleaned, group, sort(unique(c(seq(min(km), max(km), length.out = 250), 50))))
    iqr_panels[[length(iqr_panels) + 1L]] <- p
  }
  if (column == "dist_krasnodar") {
    cat("Автосервис после IQR, по прямой, относительно 50 км:\n")
    print(round(curve_distance(cleaned, 1, c(130, 175)), 2), row.names = FALSE)
  }
}

open_plot("figures/15_distance_iqr.png", 1230, c(2, 2), c(3.8, 0.8, 5.2, 1.1))
iqr_ylim <- range(vapply(iqr_panels, function(p) {
  range(p$curve$smooth, p$cleaned$low, p$cleaned$high)
}, numeric(2)))
for (p in iqr_panels) {
  cv <- p$cleaned
  color <- colors[p$group + 1L]
  xlim <- c(0, max(outside[[p$column]]))
  plot(NA, xlim = xlim, ylim = iqr_ylim, axes = FALSE, xlab = "", ylab = "",
       main = paste(industries[p$group + 1L], "·", distance_labels[[p$column]]))
  draw_axes(seq(0, xlim[2], by = 50), pretty(iqr_ylim, n = 5))
  abline(h = 0, col = muted, lwd = 1)
  polygon(c(cv$km, rev(cv$km)), c(cv$low, rev(cv$high)),
          col = adjustcolor(color, alpha.f = .15), border = NA)
  lines(p$curve$km, p$curve$smooth, col = "#52616C", lwd = 2, lty = 2)
  lines(cv$km, cv$smooth, col = color, lwd = 2.8)
  mtext("Расстояние до Краснодара, км", side = 1, line = 2.05, cex = .84, col = ink)
  mtext("Относительно 50 км, млн руб.", side = 2, line = 3.15, las = 0, cex = .83, col = ink)
}
mtext("Связь с расстоянием после исключения выбросов по IQR", outer = TRUE,
      side = 3, at = .014, adj = 0, line = 3.5, font = 2, cex = 1.37, col = ink)
mtext(sprintf("%d из %d фирм вне Краснодара, Сочи и Новороссийска  ·  правило 1,5 × IQR внутри каждой отрасли",
              nrow(iqr_data), nrow(outside)), outer = TRUE, side = 3, at = .014,
      adj = 0, line = 2.10, cex = .83, col = muted)
mtext("Сплошная — после IQR   ·   Пунктир — до IQR   ·   Полоса — поточечный 95% ДИ после IQR",
      outer = TRUE, side = 1, at = .014, adj = 0, line = 1.95, cex = .83, col = ink)
mtext("Кривые для микропредприятий, с учётом населения и категории МСП.",
      outer = TRUE, side = 1, at = .014, adj = 0, line = .52, cex = .78, col = muted)
dev.off()

open_plot("figures/14_relationships_scatter.png", 1200, c(2, 3), c(3.65, 0.8, 5.2, 1.1))
variables <- c(road_krasnodar = "По дорогам до Краснодара, км",
               settl_population = "Население пункта, тыс. чел.",
               employees_count = "Число работников")
shapes <- c(16, 17)
for (outcome in c("income", "balance")) {
  is_income <- outcome == "income"
  y_lab <- if (is_income) "Доход на работника, млн руб." else "Доходы минус расходы, млн руб. на работника"
  transform_y <- if (is_income) log10 else asinh
  y <- d[[outcome]]
  y_ticks <- if (is_income) c(.001, .01, .1, 1, 10, 100) else c(-100, -10, -1, 0, 1, 10, 100)
  y_ticks <- y_ticks[y_ticks >= min(y) & y_ticks <= max(y)]
  for (variable in names(variables)) {
    x <- d[[variable]]
    is_distance <- variable == "road_krasnodar"
    transform_x <- if (is_distance) identity else log10
    x_ticks <- switch(variable, road_krasnodar = seq(0, 350, 50),
                      settl_population = c(100, 1000, 10000, 100000, 1000000),
                      employees_count = c(1, 3, 10, 30, 100))
    groups <- cut(x, unique(c(-Inf, quantile(x[x > 0], seq(.2, .8, .2)), Inf)))
    groups <- ifelse(x == 0, 0, as.integer(groups))
    plot(NA, xlim = range(transform_x(x)), ylim = range(transform_y(y)), axes = FALSE,
         xlab = "", ylab = "")
    draw_axes(transform_x(x_ticks), transform_y(y_ticks),
              if (variable == "settl_population") c("0,1", "1", "10", "100", "1 000") else x_ticks,
              sub(".", ",", as.character(y_ticks), fixed = TRUE))
    for (group in 0:1) {
      take <- d$auto == group
      color <- colors[group + 1L]
      points(transform_x(x[take]), transform_y(y[take]), pch = shapes[group + 1L],
             col = adjustcolor(color, alpha.f = .20), cex = .8)
      medians <- aggregate(cbind(x, y)[take, ], list(bin = groups[take]), median)
      points(transform_x(medians$x), transform_y(medians$y), pch = shapes[group + 1L],
             col = color, cex = 1.4)
    }
    mtext(variables[[variable]], side = 1, line = 2.05, cex = .83, col = ink)
    if (variable == names(variables)[1]) {
      mtext(y_lab, side = 2, line = 3.35, las = 0, cex = .73, col = ink)
    }
  }
}
mtext("Финансовые показатели фирм на одного работника", outer = TRUE, side = 3,
      at = .014, adj = 0, line = 3.5, font = 2, cex = 1.37, col = ink)
mtext(sprintf("Краснодарский край, 2023  ·  %d фирмы  ·  крупные точки — медианы по диапазонам горизонтальной оси", nrow(d)),
      outer = TRUE, side = 3, at = .014, adj = 0, line = 2.10, cex = .80, col = muted)
mtext("● Продуктовая розница", outer = TRUE, side = 1, at = .014, adj = 0,
      line = 1.64, col = colors[1], cex = .84)
mtext("▲ Автосервис", outer = TRUE, side = 1, at = .30, adj = 0,
      line = 1.64, col = colors[2], cex = .84)
mtext("Доход, население и число работников — лог. шкалы. Разность доходов и расходов — шкала asinh.",
      outer = TRUE, side = 1, at = .014, adj = 0, line = .34, cex = .76, col = muted)
dev.off()
