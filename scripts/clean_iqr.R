# Границы Тьюки на исходной шкале показателя, отдельно по году и отрасли.
clean_iqr <- function(data, outcome, year = data$year, eligible = rep(TRUE, nrow(data))) {
  values <- data[[outcome]]
  stopifnot(length(values) == nrow(data), length(year) %in% c(1L, nrow(data)),
            length(eligible) == nrow(data), !anyNA(eligible),
            !anyNA(year), !anyNA(data$auto))
  year <- rep_len(year, nrow(data))
  rows <- which(eligible & is.finite(values))
  groups <- split(rows, list(year[rows], data$auto[rows]), drop = TRUE)
  log <- lapply(groups, function(rows) {
    x <- values[rows]
    q <- quantile(x, c(.25, .75), names = FALSE)
    limits <- q + c(-1.5, 1.5) * diff(q)
    data.frame(year = year[rows[1L]], auto = data$auto[rows[1L]], outcome,
               lower = limits[1L], upper = limits[2L], n_before = length(rows),
               n_after = sum(x >= limits[1L] & x <= limits[2L]))
  })
  keep <- rep(TRUE, nrow(data))
  for (i in seq_along(groups)) {
    rows <- groups[[i]]
    keep[rows] <- values[rows] >= log[[i]]$lower & values[rows] <= log[[i]]$upper
  }
  list(data = data[keep, , drop = FALSE], log = do.call(rbind, unname(log)))
}
