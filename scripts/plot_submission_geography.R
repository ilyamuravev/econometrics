plot_submission_geography <- function(slice, lag_data) {
  sectors <- c("Продуктовая розница", "Автосервис")
  colors <- c("#17488F", "#A24226")
  cities <- c("Краснодар", "Сочи", "Новороссийск")
  distances <- c("dist_krasnodar", "dist_sochi", "dist_novorossiysk")

  # Фирмы из одного населённого пункта имеют одинаковые координаты.
  slice$income_mln <- slice$rev_per_worker / 1e6
  border <- jsonlite::read_json("data/krasnodar_border.geojson")$features[[1]]$geometry
  stopifnot(identical(border$type, "MultiPolygon"))
  polygons <- lapply(border$coordinates, function(rings) {
    matrix(unlist(rings[[1L]], use.names = FALSE), ncol = 2L, byrow = TRUE)
  })
  extent <- do.call(rbind, polygons)
  centers <- slice[vapply(distances, function(col) which.min(slice[[col]]), integer(1L)), ]
  scale <- 4.2 / sqrt(max(slice$income_mln))

  png("figures/submission/enterprise_map.png", width = 10.1, height = 4.65, units = "in",
      res = 175, type = "cairo", bg = "transparent")
  par(mfrow = c(1, 2), mar = c(.6, .35, 2, .35), xpd = NA)
  for (sector in 0:1) {
    plot(range(c(extent[, 1L], slice$lon)), range(c(extent[, 2L], slice$lat)), type = "n",
         asp = 1 / cos(mean(extent[, 2L]) * pi / 180), axes = FALSE, xlab = "", ylab = "",
         main = sectors[sector + 1L])
    for (outline in polygons) polygon(outline, col = "#EBF1F8", border = "#8195B1")
    rows <- subset(slice, auto == sector)
    rows <- rows[order(rows$income_mln, decreasing = TRUE), ]
    points(rows$lon, rows$lat, pch = 21, cex = scale * sqrt(rows$income_mln),
           bg = adjustcolor(colors[sector + 1L], .19),
           col = adjustcolor(colors[sector + 1L], .44), lwd = .65)
    points(centers$lon, centers$lat, pch = 3, cex = .7, lwd = 1.5, col = "#233A55")
    text(centers$lon, centers$lat, cities, pos = c(4, 4, 2), cex = .78, col = "#233A55")
    legend("topleft", legend = c("1 млн", "5 млн", "10 млн"), title = "Руб. на сотрудника",
           pch = 21, pt.cex = scale * sqrt(c(1, 5, 10)), pt.bg = "#FFFFFF",
           col = colors[sector + 1L], cex = .72, y.intersp = 1.7, bty = "n")
  }
  invisible(dev.off())

  png("figures/submission/distributions.png", width = 10.1, height = 4,
      units = "in", res = 175, type = "cairo", bg = "transparent")
  par(mfrow = c(1, 2), mar = c(3.9, 4.1, 2, .8), mgp = c(2.5, .65, 0))
  metrics <- list(lag_data$log_rpw, lag_data$dist_krasnodar)
  titles <- c("Текущий лог. дохода на сотрудника", "До Краснодара в прошлом году, км")
  bins <- list(seq(floor(min(metrics[[1]])), ceiling(max(metrics[[1]]))),
               seq(0, 25 * ceiling(max(metrics[[2]]) / 25), by = 25))
  for (j in seq_along(metrics)) {
    shares <- vapply(0:1, function(sector) {
      counts <- hist(metrics[[j]][lag_data$auto == sector], breaks = bins[[j]], plot = FALSE)$counts
      100 * counts / sum(counts)
    }, numeric(length(bins[[j]]) - 1L))
    mids <- head(bins[[j]], -1L) + diff(bins[[j]]) / 2
    matplot(mids, shares, type = "b", lty = 1, pch = c(16, 17), col = colors,
            lwd = 2, ylim = c(0, max(shares) * 1.1), xlab = titles[j], ylab = "Доля пар, %")
    if (j == 1L) legend("topleft", sectors, col = colors, pch = c(16, 17), bty = "n", cex = .85)
  }
  invisible(dev.off())

  png("figures/submission/income_by_city_distance.png", width = 10.1, height = 4.35,
      units = "in", res = 175, type = "cairo", bg = "transparent")
  par(mfrow = c(1, 3), mar = c(3.8, 1.3, 2.2, 1), oma = c(2.6, 3.2, 0, 0),
      mgp = c(2.4, .65, 0))
  limits <- range(lag_data$log_rpw)
  breaks <- seq(0, 50 * ceiling(max(lag_data[distances]) / 50), by = 50)
  for (j in seq_along(cities)) {
    km <- lag_data[[distances[j]]]
    plot(km, lag_data$log_rpw, type = "n", xlim = range(breaks), ylim = limits,
         xlab = "", ylab = "", yaxt = "n", main = cities[j], bty = "l")
    grid(col = "#DCE5F0", lty = 1)
    if (j == 1L) axis(2, las = 1)
    for (sector in 0:1) {
      keep <- lag_data$auto == sector
      points(km[keep], lag_data$log_rpw[keep], pch = 16, cex = .56,
             col = adjustcolor(colors[sector + 1L], .13))
      bins <- cut(km[keep], breaks, include.lowest = TRUE)
      bin_median <- function(x) if (length(x) >= 5L) median(x) else NA_real_
      x <- tapply(km[keep], bins, bin_median)
      y <- tapply(lag_data$log_rpw[keep], bins, bin_median)
      lines(x, y, type = "o", lwd = 2, pch = 19, cex = .85, col = colors[sector + 1L])
    }
    if (j == 1L) legend("topleft", c("Розница", "Автосервис"), col = colors, lwd = 2,
                        bty = "n", cex = 1)
  }
  mtext("Расстояние по прямой в прошлом году, км", side = 1, outer = TRUE, line = .55)
  mtext("Лог. текущего дохода на сотрудника", side = 2, outer = TRUE, line = 1.25)
  invisible(dev.off())

  png("figures/submission/income_by_center_zone.png", width = 10.1, height = 4.2,
      units = "in", res = 175, type = "cairo", bg = "transparent")
  par(mfrow = c(1, 2), mar = c(4.5, 3.8, 2, .55), mgp = c(2.5, .65, 0))
  zones <- factor(lag_data$nearest_center, levels = cities)
  groups <- split(lag_data$log_rpw, list(lag_data$auto, zones), drop = TRUE)
  limits <- range(vapply(groups, function(x) boxplot.stats(x)$stats, numeric(5L)))
  for (sector in 0:1) {
    rows <- subset(lag_data, auto == sector)
    groups <- factor(rows$nearest_center, levels = cities)
    labels <- paste0(cities, "\nn = ", as.integer(table(groups)))
    boxplot(rows$log_rpw ~ groups, names = labels, xlab = "", xaxt = "n",
            outline = FALSE, ylim = limits,
            col = adjustcolor(colors[sector + 1L], .20), border = colors[sector + 1L],
            ylab = "Лог. текущего дохода на сотрудника", main = sectors[sector + 1L])
    axis(1, at = seq_along(labels), labels = labels, tick = FALSE, line = .6, cex.axis = 1.08)
  }
  invisible(dev.off())
}
