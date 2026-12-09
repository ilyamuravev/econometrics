# Годовые доходы на сотрудника, млн руб.; Краснодарский край, 2023.
#
# Вопрос: как удалённость от Краснодара связана с доходами на одного сотрудника
# и отличается ли эта связь у продуктовой розницы и автосервиса.
#
# Что изменилось относительно scripts/regression_profit.R и дорожных моделей:
# зависимая переменная. Было (revenue - expenditure) / employees_count / 1e6.
# Стало revenue / employees_count / 1e6. Выборка, расстояние log(1 + км),
# контроли, взаимодействия и кластерные ошибки CR1 — те же.
#
# Запуск из корня проекта (нужен только базовый R):
#   source("scripts/regression_income.R")
#
# Результаты:
#   results/income_regression_sample.csv
#   results/income_regression_coefficients.csv
#   results/income_regression_summary.csv
#   results/income_regression_comparison.csv
#   figures/12_income_per_worker_krasnodar.png

d0 <- read.csv('data/krasnodar_2023_regression.csv', stringsAsFactors = FALSE)
d0$income_per_worker <- d0$revenue / d0$employees_count / 1e6
d0$profit_per_worker <- (d0$revenue - d0$expenditure) / d0$employees_count / 1e6
stopifnot(max(abs(d0$income_per_worker - d0$rev_per_worker / 1e6)) < 1e-8)

centers <- c('krasnodar', 'sochi', 'novorossiysk', 'nearest')
types <- c(straight = 'dist', road = 'road')

vars <- c('income_per_worker', 'profit_per_worker', paste0('ln_dist_', centers),
          paste0('ln_road_', centers), 'auto', 'small', 'ln_settl_pop', 'settlement_id')
bad_pop <- !is.finite(d0$ln_settl_pop)
d <- d0[!bad_pop & complete.cases(d0[vars]), ]
stopifnot(nrow(d) > 0, all(d$employees_count > 0), all(d$revenue > 0), !anyDuplicated(d$tin))

d$in_krasnodar <- as.integer(d$dist_krasnodar == 0)
d$in_sochi <- as.integer(d$dist_sochi == 0)
d$in_novorossiysk <- as.integer(d$dist_novorossiysk == 0)
stopifnot(all(d$in_krasnodar + d$in_sochi + d$in_novorossiysk == as.integer(d$dist_nearest == 0)))

q <- quantile(d$income_per_worker, c(.01, .99))
trimmed <- d[d$income_per_worker >= q[1] & d$income_per_worker <= q[2], ]
noncenter <- d[d$dist_nearest > 0, ]
q_nc <- quantile(noncenter$income_per_worker, c(.01, .99))
noncenter_trimmed <- noncenter[noncenter$income_per_worker >= q_nc[1] &
                                  noncenter$income_per_worker <= q_nc[2], ]

n_settl <- function(x) length(unique(x$settlement_id))
sample_log <- data.frame(
  step = c('prepared_table', 'excluded_zero_population', 'common_sample',
           'trimmed_sample', 'noncenter_sample', 'noncenter_trimmed'),
  firms = c(nrow(d0), sum(bad_pop), nrow(d), nrow(trimmed), nrow(noncenter), nrow(noncenter_trimmed)),
  settlements = c(n_settl(d0), length(unique(d0$settlement_id[bad_pop])),
                  n_settl(d), n_settl(trimmed), n_settl(noncenter), n_settl(noncenter_trimmed)),
  note = c('data/krasnodar_2023_regression.csv',
           paste(unique(d0$settlement[bad_pop]), collapse = '; '),
           'та же выборка, что в регрессиях разности доходов и расходов',
           sprintf('income_per_worker в [%.3f; %.3f] млн руб. (1-й и 99-й процентили)', q[1], q[2]),
           'не в Краснодаре, Сочи и Новороссийске',
           sprintf('вне центров, income_per_worker в [%.3f; %.3f]', q_nc[1], q_nc[2])))
print(sample_log, row.names = FALSE)

cat('\nДоходы на сотрудника, млн руб.: медиана / среднее\n')
for (ind in c(0, 1)) {
  x <- d$income_per_worker[d$auto == ind]
  cat(sprintf('  %s  n=%d  медиана %.2f  среднее %.2f\n',
              if (ind == 0) 'розница   ' else 'автосервис', length(x), median(x), mean(x)))
}

cluster_vcov <- function(model, cluster) {
  X <- model.matrix(model)
  u <- residuals(model)
  n <- nrow(X); k <- ncol(X); g <- length(unique(cluster))
  stopifnot(length(cluster) == n, g > 1, model$rank == k)
  scores <- rowsum(X * u, group = cluster, reorder = FALSE)
  stopifnot(max(abs(colSums(scores))) < 1e-6)
  bread <- solve(crossprod(X))
  (g / (g - 1)) * ((n - 1) / (n - k)) * bread %*% crossprod(scores) %*% bread
}
lincom <- function(model, V, L, g) {
  estimate <- sum(L * coef(model))
  se <- sqrt(drop(t(L) %*% V %*% L))
  critical <- qt(.975, g - 1)
  data.frame(estimate = estimate, se_cluster = se,
             conf_low = estimate - critical * se, conf_high = estimate + critical * se,
             p_value = 2 * pt(abs(estimate / se), g - 1, lower.tail = FALSE))
}

# Основная спецификация слайда 8: расстояние * (отрасль + размер) + ln населения.
# Плюс проверки, которые уже меняли вывод: хвосты, влиятельная фирма, фирмы вне центров.
# Каждый центр по-прежнему оценивается отдельно; на слайд идёт Краснодар.
interaction_rhs <- 'X * (auto + small) + ln_settl_pop'
controls_rhs <- 'X + auto + small + ln_settl_pop'
center_rhs <- 'X * (auto + small) + ln_settl_pop + in_krasnodar + in_sochi + in_novorossiysk'

make_formula <- function(outcome, rhs, type, center) {
  as.formula(paste(outcome, '~', gsub('X', paste0('ln_', type, '_', center), rhs, fixed = TRUE)))
}

top_cook <- list()
for (center in 'krasnodar') {
  cook <- sapply(types, function(type)
    cooks.distance(lm(make_formula('income_per_worker', interaction_rhs, type, center), data = d)))
  i <- which.max(apply(cook, 1, max))
  top_cook[[center]] <- list(row = i, tin = d$tin[i], settlement = d$settlement[i],
                             industry = d$industry[i], income = d$income_per_worker[i],
                             same_in_both = all(apply(cook, 2, which.max) == i))
}

data_for <- function(sample, center = 'krasnodar') {
  switch(sample,
         all = d,
         trimmed = trimmed,
         no_top_cook = d[-top_cook[[center]]$row, ],
         noncenter = noncenter,
         noncenter_trimmed = noncenter_trimmed,
         stop('неизвестная выборка'))
}

specs <- rbind(
  data.frame(model = 'controls', center = 'krasnodar', rhs = controls_rhs,
             sample = 'all', outcome = 'income_per_worker', stringsAsFactors = FALSE),
  data.frame(model = 'interactions', center = 'krasnodar', rhs = interaction_rhs,
             sample = c('all', 'trimmed', 'no_top_cook', 'noncenter', 'noncenter_trimmed'),
             outcome = 'income_per_worker', stringsAsFactors = FALSE),
  data.frame(model = 'center_indicators', center = 'krasnodar', rhs = center_rhs,
             sample = 'all', outcome = 'income_per_worker', stringsAsFactors = FALSE),
  # Прежняя зависимая переменная на тех же выборках — только чтобы увидеть, сменился ли вывод.
  data.frame(model = 'interactions', center = 'krasnodar', rhs = interaction_rhs,
             sample = c('all', 'trimmed', 'noncenter'),
             outcome = 'profit_per_worker', stringsAsFactors = FALSE)
)
# Обрезка для прежней переменной — по её собственным хвостам, не по доходам.
profit_q <- quantile(d$profit_per_worker, c(.01, .99))
profit_trimmed <- d[d$profit_per_worker >= profit_q[1] & d$profit_per_worker <= profit_q[2], ]

coef_rows <- list(); summary_rows <- list(); comparison_rows <- list()
for (i in seq_len(nrow(specs))) {
  sp <- specs[i, ]
  data <- data_for(sp$sample, sp$center)
  if (sp$outcome == 'profit_per_worker' && sp$sample == 'trimmed') data <- profit_trimmed
  g <- n_settl(data)
  for (distance in names(types)) {
    type <- types[[distance]]
    m <- lm(make_formula(sp$outcome, sp$rhs, type, sp$center), data = data)
    V <- cluster_vcov(m, data$settlement_id)
    k <- length(coef(m))
    for (j in seq_len(k)) {
      L <- replace(rep(0, k), j, 1)
      coef_rows[[length(coef_rows) + 1]] <- data.frame(
        outcome = sp$outcome, distance = distance, model = sp$model, sample = sp$sample,
        term = sub(paste0('ln_', type, '_'), 'ln_distance_', names(coef(m))[j]),
        lincom(m, V, L, g), stringsAsFactors = FALSE)
    }
    summary_rows[[length(summary_rows) + 1]] <- data.frame(
      outcome = sp$outcome, distance = distance, model = sp$model, sample = sp$sample,
      n = nobs(m), clusters = g, r_squared = summary(m)$r.squared, stringsAsFactors = FALSE)

    if (sp$model %in% c('interactions', 'center_indicators')) {
      x <- paste0('ln_', type, '_', sp$center)
      for (group in c('retail', 'auto', 'difference')) {
        L <- setNames(rep(0, k), names(coef(m)))
        if (group != 'difference') L[x] <- 1
        if (group != 'retail') L[paste0(x, ':auto')] <- 1
        comparison_rows[[length(comparison_rows) + 1]] <- data.frame(
          outcome = sp$outcome, distance = distance, model = sp$model, sample = sp$sample,
          group = group, n = nobs(m), clusters = g, lincom(m, V, L, g), stringsAsFactors = FALSE)
      }
    }
    if (sp$model == 'controls') {
      x <- paste0('ln_', type, '_', sp$center)
      L <- setNames(rep(0, k), names(coef(m))); L[x] <- 1
      comparison_rows[[length(comparison_rows) + 1]] <- data.frame(
        outcome = sp$outcome, distance = distance, model = sp$model, sample = sp$sample,
        group = 'all_firms', n = nobs(m), clusters = g, lincom(m, V, L, g), stringsAsFactors = FALSE)
    }
  }
}

coefficients <- do.call(rbind, coef_rows)
summary_table <- do.call(rbind, summary_rows)
comparison <- do.call(rbind, comparison_rows)
to_100 <- log(101 / 11)
comparison$effect_10_to_100km <- comparison$estimate * to_100
rownames(comparison) <- NULL

write.csv(sample_log, 'results/income_regression_sample.csv', row.names = FALSE)
write.csv(coefficients, 'results/income_regression_coefficients.csv', row.names = FALSE)
write.csv(summary_table, 'results/income_regression_summary.csv', row.names = FALSE)
write.csv(comparison, 'results/income_regression_comparison.csv', row.names = FALSE)

cat('\nСамая влиятельная фирма по расстоянию Кука:\n')
tc <- top_cook$krasnodar
cat(sprintf('  ИНН %s, %s, %s, доходы %.2f млн руб. на сотрудника; одна и та же для прямой и дорог: %s\n',
            tc$tin, tc$settlement, tc$industry, tc$income, tc$same_in_both))

show <- comparison[comparison$distance == 'straight' & comparison$outcome == 'income_per_worker', ]
num <- sapply(show, is.numeric)
show[num] <- lapply(show[num], round, 3)
cat('\nДоходы на сотрудника, расстояние по прямой, млн руб. на сотрудника при log(1 + км)\n')
print(show[, c('model', 'sample', 'group', 'n', 'estimate', 'conf_low', 'conf_high', 'p_value', 'effect_10_to_100km')],
      row.names = FALSE)

if (requireNamespace('sandwich', quietly = TRUE)) {
  m <- lm(make_formula('income_per_worker', interaction_rhs, 'dist', 'krasnodar'), data = d)
  diff_se <- max(abs(sqrt(diag(cluster_vcov(m, d$settlement_id))) -
                       sqrt(diag(sandwich::vcovCL(m, cluster = d$settlement_id, type = 'HC1')))))
  cat('\nРасхождение кластерных ошибок с sandwich::vcovCL (HC1):', signif(diff_se, 3), '\n')
}

# График для слайда. Вне центров интервалы в несколько миллионов и на этой шкале
# схлопнули бы основное сравнение, поэтому они остаются в подписи, не на рисунке.
plot_rows <- comparison[comparison$outcome == 'income_per_worker' &
                          comparison$distance == 'straight' &
                          comparison$model == 'interactions' &
                          comparison$sample %in% c('all', 'trimmed', 'no_top_cook'), ]
sample_names <- c(all = 'Полная выборка', trimmed = 'Без 1% хвостов',
                  no_top_cook = 'Без одной фирмы')
group_names <- c(retail = 'Розница', auto = 'Автосервис', difference = 'Автосервис − розница')
colors <- c(all = '#0B5564', trimmed = '#F47B50', no_top_cook = '#C4922A')
shapes <- c(all = 19, trimmed = 15, no_top_cook = 17)
offset <- c(all = 0.22, trimmed = 0, no_top_cook = -0.22)
y_base <- setNames(3:1, names(group_names))

png('figures/12_income_per_worker_krasnodar.png', width = 1680, height = 1040, res = 170)
par(mar = c(4.6, 13.4, 1.4, 1.1), col.axis = '#5f5b57', fg = '#5f5b57', family = 'sans', bg = 'white')
plot(NA, xlim = c(-0.85, 0.85), ylim = c(0.35, 4.25), yaxt = 'n', xaxt = 'n', ylab = '',
     xlab = 'Коэффициент при ln(1 + км по прямой), млн руб. на сотрудника',
     main = '', cex.lab = 1.05)
ticks <- axTicks(1)
axis(1, at = ticks, labels = gsub('-', '\u2212', format(ticks, decimal.mark = ',', trim = TRUE)))
abline(v = 0, col = '#171717', lty = 2, lwd = 1)
axis(2, at = y_base, labels = group_names, las = 1, tick = FALSE, cex.axis = 1.15, col.axis = '#171717')
for (smp in names(sample_names)) {
  p <- plot_rows[plot_rows$sample == smp, ]
  y <- y_base[p$group] + offset[smp]
  segments(p$conf_low, y, p$conf_high, y, col = colors[smp], lwd = 3.2)
  points(p$estimate, y, pch = shapes[smp], col = colors[smp], cex = 1.45)
}
legend(-0.85, 4.22, legend = sample_names, col = colors, lwd = 3, pch = shapes,
       bty = 'n', cex = 1.02, text.col = '#171717', horiz = TRUE)
dev.off()
