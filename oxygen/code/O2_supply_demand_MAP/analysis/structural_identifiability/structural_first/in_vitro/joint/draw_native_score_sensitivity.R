# One PDF page per mechanism, with separate production and V7 objective axes.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
curves <- read.delim(args[[1L]], stringsAsFactors = FALSE, na.strings = "")
parameters <- unique(curves$parameter)
stopifnot(length(parameters) == 14L, setequal(curves$environment, c("production", "v7")))
colors <- c(total = "#1C2E42", growth = "#27649B", count = "#27649B",
            death = "#A23C3E", karyotype = "#703688", flow = "#087D73")
parts <- list(production = c("total", "growth", "karyotype", "flow"),
              v7 = c("total", "count", "death", "karyotype", "flow"))
environment <- c(production = "Seed144 production  |  Delta Q", v7 = "V7 joint optimum  |  Delta J")
ink <- "#263C50"
axis_color <- "#768C9F"
grid_color <- "#E3EAF0"
number <- function(x) formatC(x, format = "g", digits = 3, flag = "", drop0trailing = TRUE)

curve_panel <- function(rows, arm, near) {
  columns <- paste0("delta_", parts[[arm]])
  if (near) rows <- rows[abs(rows$perturbation_pct) <= 10 + 1e-9, ]
  x <- if (near) rows$perturbation_pct else rows$native_coordinate
  xlim <- if (near) c(-10, 10) else c(0, 1)
  x0 <- x[rows$point_id == "Base"]
  data <- as.matrix(rows[columns])
  local_scale <- if (arm == "production") 0.01 else 1
  transform <- function(y) if (near) y else sign(y) * log1p(abs(y) / local_scale)
  values <- transform(data)
  yr <- range(values, finite = TRUE)
  if (diff(yr) == 0) yr <- yr + c(-1, 1) * local_scale
  pad <- diff(yr) * 0.12
  ylim <- yr + c(-pad, pad)
  plot(NA, xlim = xlim, ylim = ylim, axes = FALSE, xlab = "", ylab = "",
       main = if (near) "Within 10% of the reference" else environment[[arm]], col.main = ink, cex.main = 0.92)
  at_y <- pretty(yr, n = 4)
  at_y <- at_y[at_y >= ylim[1L] & at_y <= ylim[2L]]
  labels <- if (near) at_y else sign(at_y) * local_scale * expm1(abs(at_y))
  abline(h = at_y, col = grid_color)
  abline(h = 0, v = x0, col = axis_color, lty = 3)
  axis(1, cex.axis = 0.72, col.axis = ink, col = axis_color)
  axis(2, at = at_y, labels = number(labels), las = 2, cex.axis = 0.7, col.axis = ink, col = axis_color)
  mtext(if (near) "Change in parameter (%)" else "Registered parameter domain (0 = lower, 1 = upper)",
        side = 1, line = 2.0, cex = 0.67, col = ink)
  mtext(if (near) "Score change" else "Score change (signed log spacing)", side = 2,
        line = 3.7, cex = 0.65, col = ink)
  block <- rows$day_block
  for (term in rev(parts[[arm]])) {
    key <- match(paste0("delta_", term), columns)
    y <- values[, key]
    color <- colors[[term]]
    for (group in unique(block)) {
      active <- block == group
      lines(x[active], y[active], col = color, lwd = if (term == "total") 1.65 else 1)
    }
    points(x, y, col = color, pch = 16, cex = if (term == "total") 0.62 else 0.39)
  }
  excluded <- rows$status != "Verified"
  points(x[excluded], rep(ylim[1L] + pad * 0.4, sum(excluded)), pch = 4, col = axis_color, cex = 0.61)
  if (arm == "production") {
    switched <- !excluded & (rows$changed_observation_days > 0 | rows$changed_propagation_days > 0)
    points(x[switched], values[switched, 1L], pch = 24, bg = "white", col = colors[["total"]], cex = 0.85)
  }
  if (near) {
    legend("topleft", bty = "n", horiz = TRUE, legend = tools::toTitleCase(parts[[arm]]),
           col = colors[parts[[arm]]], pch = 16, cex = 0.67, x.intersp = 0.5)
  }
}

prediction_panel <- function(rows, max_tv) {
  x <- rows$native_coordinate
  center <- rows$point_id == "Base"
  plot(NA, xlim = c(0, 1), ylim = c(0, max_tv * 1.13), axes = FALSE,
       xlab = "", ylab = "", main = "Maximum distribution change", cex.main = 0.92, col.main = ink)
  ticks <- pretty(c(0, max_tv), n = 4L)
  abline(h = ticks, v = x[center], col = grid_color, lty = 3)
  axis(1, cex.axis = 0.72, col.axis = ink, col = axis_color)
  axis(2, at = ticks, labels = number(ticks), las = 2, cex.axis = 0.7, col.axis = ink, col = axis_color)
  mtext("Registered parameter domain", side = 1, line = 2.0, cex = 0.67, col = ink)
  mtext("Total variation distance", side = 2, line = 3.7, cex = 0.65, col = ink)
  for (kind in c("karyotype", "flow")) {
    shift <- rows[[paste0(kind, "_max_change")]]
    shift[center] <- 0
    for (block in unique(rows$day_block)) {
      index <- rows$day_block == block
      lines(x[index], shift[index], col = colors[[kind]], lwd = 1.0)
    }
    points(x, shift, pch = 16, col = colors[[kind]], cex = 0.50)
  }
  legend("topleft", bty = "n", horiz = TRUE, legend = c("Karyotype", "Flow"),
         pch = 16, col = colors[c("karyotype", "flow")], cex = 0.63)
}

cairo_pdf(args[[2L]], width = 12.2, height = 10.6, family = "sans", bg = "white")
for (name in parameters) {
  rows <- subset(curves, parameter == name)
  production <- subset(rows, environment == "production")
  joint <- subset(rows, environment == "v7")
  max_tv <- max(rows$karyotype_max_change, rows$flow_max_change, 1e-4, na.rm = TRUE)
  par(mfrow = c(3, 2), oma = c(2.4, 0.6, 4.2, 0.5), mar = c(3.4, 5.8, 1.8, 1.0))
  curve_panel(production, "production", FALSE)
  curve_panel(joint, "v7", FALSE)
  curve_panel(production, "production", TRUE)
  curve_panel(joint, "v7", TRUE)
  prediction_panel(production, max_tv)
  prediction_panel(joint, max_tv)
  mtext(paste("Fixed-parameter sensitivity", name, sep = "  |  "),
        side = 3, line = 2.12, font = 2, cex = 1.2, col = ink, outer = TRUE)
  text <- sprintf("Reference values   production %s   /   V7 %s   |   Higher scores indicate a worse fit",
                  number(production$value[production$point_id == "Base"]),
                  number(joint$value[joint$point_id == "Base"]))
  mtext(text, side = 3, line = 0.86, cex = 0.79, col = ink, outer = TRUE)
  mtext("Open triangles mark production day switches from the reference. Crosses mark unavailable scores.",
        side = 1, line = 0.9, cex = 0.68, col = ink, outer = TRUE)
}
invisible(dev.off())
