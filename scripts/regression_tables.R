# Таблицы из результатов scripts/regression_profit.R; запуск из корня проекта.
coefficients <- read.csv('results/profit_regression_coefficients.csv')
summary <- read.csv('results/profit_regression_summary.csv')
stopifnot(!anyDuplicated(summary$model), setequal(summary$model, coefficients$model))

titles <- c(
  krasnodar = 'Краснодар: простая модель',
  controls = 'Краснодар: контрольные переменные',
  interactions = 'Краснодар: взаимодействия',
  nearest = 'Ближайший центр: контрольные переменные',
  trimmed = 'Краснодар: без крайних значений',
  population_groups = 'Краснодар: группы по населению',
  population_groups_trimmed = 'Краснодар: группы по населению, без крайних значений',
  krasnodar_all_interactions = 'Краснодар: взаимодействия, полная выборка',
  krasnodar_trimmed_interactions = 'Краснодар: взаимодействия, без крайних значений',
  sochi_all_interactions = 'Сочи: взаимодействия, полная выборка',
  sochi_trimmed_interactions = 'Сочи: взаимодействия, без крайних значений',
  novorossiysk_all_interactions = 'Новороссийск: взаимодействия, полная выборка',
  novorossiysk_trimmed_interactions = 'Новороссийск: взаимодействия, без крайних значений',
  nearest_all_interactions = 'Ближайший центр: взаимодействия, полная выборка',
  nearest_trimmed_interactions = 'Ближайший центр: взаимодействия, без крайних значений',
  sochi_without_max = 'Сочи: взаимодействия, без максимального значения'
)
stopifnot(setequal(names(titles), summary$model))

lines <- c(
  '# Таблицы регрессионных моделей', '',
  'Зависимая переменная: разность годовых доходов и расходов на одного сотрудника, млн руб. Данные: юридические лица микро- и малых предприятий Краснодарского края за 2023 год.', '',
  'Расстояния — по прямой; переменные расстояния равны log(1 + расстояние в км). auto: автосервис = 1, розница = 0; small: малое предприятие = 1, микро = 0. ln_settl_pop — логарифм населения. Базовая группа населения — менее 10 тыс. жителей.', '',
  'Стандартные ошибки кластеризованы по населённому пункту (CR1). ДИ — 95%-й доверительный интервал; p-значения рассчитаны по t-распределению с числом степеней свободы, равным числу кластеров минус один. Без крайних значений: исключены наблюдения ниже 1-го и выше 99-го процентиля зависимой переменной.', '',
  'Модели interactions и krasnodar_all_interactions совпадают и приведены отдельно в соответствии с исходными результатами. Каждый центр оценивается в отдельной модели.', ''
)
for (i in seq_len(nrow(summary))) {
  s <- summary[i, ]
  d <- coefficients[coefficients$model == s$model, ]
  rows <- sprintf('| `%s` | %.4f | %.4f | [%.4f; %.4f] | %s |',
                  d$term, d$estimate, d$se_cluster, d$conf_low, d$conf_high,
                  ifelse(d$p_value < 0.0001, '< 0.0001', sprintf('%.4f', d$p_value)))
  lines <- c(lines, paste0('## ', i, '. ', titles[[s$model]], ' (`', s$model, '`)'), '',
             sprintf('Наблюдений: %d; населённых пунктов: %d; R²: %.4f.', s$n, s$clusters, s$r_squared), '',
             '| Переменная | Коэффициент | Ст. ошибка | 95% ДИ | p-значение |',
             '|---|---:|---:|---:|---:|', rows, '')
}
writeLines(lines, 'results/regression_tables_RU.md', useBytes = TRUE)
