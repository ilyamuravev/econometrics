# Запуск из корня проекта: Rscript scripts/prepare_panel.R

extract_kda <- function(source_file, scratch) {
  input <- file(source_file, open = "r")
  on.exit(close(input))
  header <- readLines(input, n = 1L)
  fields <- names(read.table(text = header, sep = ";", header = TRUE))
  stopifnot(identical(head(fields, 2L), c("tin", "year")))
  parts <- character()
  n_read <- 0L

  repeat {
    lines <- readLines(input, n = 200000L)
    if (!length(lines)) break
    kept <- lines[grepl('"RU-KDA"', lines, fixed = TRUE, useBytes = TRUE)]
    if (length(kept)) {
      year <- sub('^"[^"]*";([0-9]{4});.*$', "\\1", kept,
                  perl = TRUE, useBytes = TRUE)
      if (any(!grepl("^[0-9]{4}$", year))) {
        stop("Не удалось определить год в строке с RU-KDA")
      }
      for (rows in split(seq_along(kept), year)) {
        key <- year[rows[1L]]
        if (!key %in% names(parts)) {
          parts[key] <- file.path(scratch, paste0(key, ".csv"))
          writeLines(header, parts[[key]], useBytes = TRUE)
        }
        cat(kept[rows], file = parts[[key]], sep = "\n", append = TRUE)
      }
    }
    n_read <- n_read + length(lines)
    if (n_read %% 5000000L == 0L) message("Прочитано строк: ", n_read)
  }
  if (!length(parts)) stop("В источнике нет строк Краснодарского края")
  message("Всего прочитано строк: ", n_read)
  parts[order(names(parts))]
}

fix_oktmo <- function(x) {
  x <- trimws(x)
  pad <- which(nchar(x) %in% c(7L, 10L))
  x[pad] <- paste0("0", x[pad])
  x
}

squish <- function(x) trimws(gsub("[\\h\\v]+", " ", x, perl = TRUE))

name_key <- function(x) gsub("ё", "е", tolower(squish(x)), fixed = TRUE)

clean_year <- function(path, year) {
  wanted <- c("tin", "year", "kind", "category", "activity_code_main",
              "region_iso_code", "settlement", "settlement_type", "oktmo", "lat",
              "lon", "start_date", "end_date", "revenue", "expenditure",
              "employees_count")
  fields <- names(read.table(text = readLines(path, n = 1L), sep = ";", header = TRUE))
  missing_fields <- setdiff(wanted, fields)
  if (length(missing_fields)) stop("Не найдены столбцы: ", paste(missing_fields, collapse = ", "))
  d <- read.csv(path, sep = ";", colClasses = ifelse(fields %in% wanted, "character", "NULL"),
                na.strings = c("", "NA"), fill = FALSE, encoding = "UTF-8")
  in_scope <- which(d$region_iso_code == "RU-KDA" & d$year == as.character(year))
  d <- d[in_scope, ]
  n <- c(raw_region = nrow(d))
  d$tin <- trimws(d$tin)
  d <- d[grepl("^[0-9]{10}([0-9]{2})?$", d$tin), ]
  n["valid_tin"] <- nrow(d)

  for (field in c("year", "kind", "category", "lat", "lon", "revenue",
                  "expenditure", "employees_count")) {
    d[[field]] <- as.numeric(d[[field]])
  }
  d$year <- as.integer(d$year)
  d$start_date <- as.Date(d$start_date, format = "%Y-%m-%d")
  d$end_date <- as.Date(d$end_date, format = "%Y-%m-%d")
  d$oktmo <- fix_oktmo(d$oktmo)
  d$settlement <- squish(d$settlement)
  d$activity_code_main <- trimws(d$activity_code_main)

  # При равенстве обеих дат сохраняется первая запись в исходном CSV.
  d <- d[order(d$tin, d$end_date, d$start_date, method = "radix",
               decreasing = c(FALSE, TRUE, TRUE), na.last = TRUE), ]
  first <- !duplicated(d$tin)
  dated <- d[c("tin", "end_date", "start_date")]
  latest_ties <- sum(first & duplicated(dated, fromLast = TRUE))
  d <- d[first, ]
  n["unique_firm_year"] <- nrow(d)
# ---- filter-structure ----
  d <- subset(d, kind == 1L)
  n["legal_entity"] <- nrow(d)
  d <- subset(d, category %in% c(1L, 2L))
  n["micro_small"] <- nrow(d)
  d <- subset(d, grepl("^47\\.11|^45\\.20", activity_code_main))
  n["target_okved"] <- nrow(d)
  missing_revenue <- sum(!is.finite(d$revenue))
  zero_revenue <- sum(d$revenue == 0, na.rm = TRUE)
  missing_employees <- sum(!is.finite(d$employees_count))
# ---- filter-income ----
  d <- subset(d, is.finite(revenue) & revenue > 0)
  n["positive_revenue"] <- nrow(d)
  d <- subset(d, is.finite(employees_count) & employees_count > 0)
  n["positive_employees"] <- nrow(d)
  d <- subset(d, lat >= 43 & lat <= 47.5 & lon >= 36 & lon <= 42)
  n["valid_coordinates"] <- nrow(d)
# ---- classify-firms ----

  d$industry <- factor(ifelse(grepl("^47\\.11", d$activity_code_main), "retail", "auto"),
                       levels = c("retail", "auto"))
  d$auto <- as.integer(d$industry == "auto")
  d$size <- factor(d$category, levels = c(1L, 2L), labels = c("micro", "small"))
  d$small <- as.integer(d$category == 2L)
  d$rev_per_worker <- d$revenue / d$employees_count
  d$log_rpw <- log(d$rev_per_worker)
  d$log_emp <- log(d$employees_count)
  d$expenditure[!is.finite(d$expenditure)] <- NA_real_
  d$profit <- d$revenue - d$expenditure
  d$profit_per_worker <- d$profit / d$employees_count
  d$outlier_1_99 <- integer(nrow(d))
  for (rows in split(seq_len(nrow(d)), d$industry, drop = TRUE)) {
    values <- d$rev_per_worker[rows]
    limits <- quantile(values, c(0.01, 0.99), names = FALSE)
    d$outlier_1_99[rows] <- as.integer(values < limits[1L] | values > limits[2L])
  }
  d$settlement_id <- paste(d$oktmo, d$settlement, sep = "_")
  d <- d[setdiff(names(d), c("region_iso_code", "kind"))]
  n["latest_date_tied_keys"] <- latest_ties
  n["target_missing_revenue"] <- missing_revenue
  n["target_zero_revenue"] <- zero_revenue
  n["target_missing_employees"] <- missing_employees
  n["missing_expenditure"] <- sum(is.na(d$expenditure))
  n["flagged_revenue_per_worker"] <- sum(d$outlier_1_99)
  list(data = d, log = data.frame(year = year, step = names(n), n = unname(n)))
}

# ---- haversine-code ----
haversine_km <- function(lat1, lon1, lat2, lon2) {
  to_rad <- pi / 180
  dlat <- (lat2 - lat1) * to_rad
  dlon <- (lon2 - lon1) * to_rad
  a <- sin(dlat / 2)^2 + cos(lat1 * to_rad) * cos(lat2 * to_rad) * sin(dlon / 2)^2
  2 * 6371 * asin(pmin(1, sqrt(a)))
}

# ---- add-geography ----
add_geography <- function(d, settlements_file) {
  # Координаты центров из выборки 2023 года, фиксированные для всей панели.
  centers <- data.frame(
    slug = c("krasnodar", "sochi", "novorossiysk"),
    name = c("Краснодар", "Сочи", "Новороссийск"),
    lat = c(45.04016, 43.585457, 44.723503),
    lon = c(38.975964, 39.723156, 37.768612)
  )
  dist_cols <- paste0("dist_", centers$slug)
  for (i in seq_len(nrow(centers))) {
    d[[dist_cols[i]]] <- haversine_km(d$lat, d$lon, centers$lat[i], centers$lon[i])
    d[[paste0("ln_", dist_cols[i])]] <- log1p(d[[dist_cols[i]]])
  }
  nearest <- max.col(-as.matrix(d[dist_cols]), ties.method = "first")
  d$dist_nearest <- as.matrix(d[dist_cols])[cbind(seq_len(nrow(d)), nearest)]
  d$nearest_center <- centers$name[nearest]
  d$ln_dist_nearest <- log1p(d$dist_nearest)
  d$in_center <- as.integer(d$dist_nearest == 0)

  reference <- read.csv(settlements_file, colClasses = c(oktmo = "character"), encoding = "UTF-8")
  reference <- subset(reference, grepl("Краснодарский", region, fixed = TRUE))
  reference$key <- name_key(reference$settlement)
  reference$oktmo <- fix_oktmo(reference$oktmo)
  place_key <- function(oktmo, key) {
    ifelse(is.na(oktmo) | is.na(key) | !nzchar(key), NA_character_, paste(oktmo, key, sep = "\r"))
  }
  reference_place <- place_key(reference$oktmo, reference$key)
  direct <- which(!is.na(reference_place) & !duplicated(reference_place) &
                    !duplicated(reference_place, fromLast = TRUE))
  firm_key <- name_key(d$settlement)
  match_row <- direct[match(place_key(d$oktmo, firm_key), reference_place[direct])]
  d$settl_population <- reference$population[match_row]
  d$settlement_160 <- reference$settlement[match_row]
  d$pop_match <- ifelse(is.na(d$settl_population), "not matched", "oktmo+name")

  # При отсутствии однозначной пары ОКТМО и названия ищем одноимённый пункт в 10 км.
  for (i in which(is.na(d$settl_population) & !is.na(firm_key) & nzchar(firm_key))) {
    candidates <- which(reference$key == firm_key[i] & !is.na(reference$population) &
                          is.finite(reference$latitude_dd) & is.finite(reference$longitude_dd))
    if (!length(candidates)) next
    dist <- haversine_km(d$lat[i], d$lon[i], reference$latitude_dd[candidates],
                         reference$longitude_dd[candidates])
    nearest <- which.min(dist)
    if (dist[nearest] <= 10) {
      d$settl_population[i] <- reference$population[candidates[nearest]]
      d$settlement_160[i] <- reference$settlement[candidates[nearest]]
      d$pop_match[i] <- "name+coords"
    }
  }
  d$ln_settl_pop <- log(d$settl_population)
  d
}

finish_panel <- function(parts) {
  years <- as.integer(names(parts))
  annual <- Map(clean_year, parts, years)
  d <- do.call(rbind, unname(lapply(annual, `[[`, "data")))
  if (!nrow(d)) stop("После очистки не осталось наблюдений")
  d <- add_geography(d, "settlements_12032021/data.csv")
  rownames(d) <- NULL
  attr(d, "source_years") <- sort(years)
  stopifnot(!anyDuplicated(d[c("tin", "year")]), all(is.finite(d$rev_per_worker)),
            all(d$rev_per_worker > 0), all(d$dist_nearest >= 0))
  log <- do.call(rbind, unname(lapply(annual, `[[`, "log")))
  matches <- as.data.frame(table(
    year = factor(d$year, levels = years),
    step = factor(d$pop_match, levels = c("oktmo+name", "name+coords", "not matched"))
  ))
  names(matches)[3L] <- "n"
  matches$year <- as.integer(as.character(matches$year))
  log <- rbind(log, matches)
  log <- log[order(log$year), ]
  rownames(log) <- NULL
  attr(d, "cleaning_log") <- log
  rds <- tempfile("panel-", tmpdir = "data")
  on.exit(unlink(rds))
  saveRDS(d, rds)
  stopifnot(file.rename(rds, "data/krasnodar_panel_clean.rds"))
  message("Наблюдений фирма–год: ", nrow(d), "; уникальных ИНН: ", length(unique(d$tin)))
}

prepare_panel <- function() {
  source_file <- "data/raw/panel.csv"
  if (!file.exists(source_file)) stop("Не найден исходный файл ", source_file)
  scratch <- tempfile("kda-")
  dir.create(scratch)
  on.exit(unlink(scratch, recursive = TRUE))
  finish_panel(extract_kda(source_file, scratch))
}

if (sys.nframe() == 0L) prepare_panel()
