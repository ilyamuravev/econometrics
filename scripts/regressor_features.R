# Базовые коды 45.20 и 47.11 остаются в индикаторе отрасли.
okved_codes <- c(paste0("45.20.", 1:3), paste0("47.11.", 1:3))
okved_terms <- paste0("okved_", gsub("[.]", "_", okved_codes))

add_regressor_features <- function(data) {
  data$log_population <- log1p(data$settl_population)
  data$urban <- as.integer(data$settlement_type %in% c("г", "пгт"))
  for (i in seq_along(okved_codes)) {
    data[[okved_terms[i]]] <- as.integer(data$activity_code_main == okved_codes[i])
  }
  data$ln_cost_per_worker <- log1p(data$expenditure / data$employees_count / 1e6)
  data
}

add_road_regressors <- function(data, road) {
  stopifnot(!anyDuplicated(road$settlement_id))
  columns <- c("road_krasnodar", "road_sochi", "road_novorossiysk")
  km <- road[match(data$settlement_id, road$settlement_id), columns]
  stopifnot(all(is.finite(as.matrix(km))), all(km >= 0))
  data$ln_dist_krasnodar <- log1p(km$road_krasnodar)
  data$ln_dist_nearest <- log1p(do.call(pmin, km))
  data
}
