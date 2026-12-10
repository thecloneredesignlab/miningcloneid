# Draw the same verified sensitivity ranges on two display scales.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 4L, dir.exists(args[[4L]]))
load_table <- function(path) read.delim(path, stringsAsFactors = FALSE, na.strings = "")
directions <- load_table(args[[1L]])
domains <- list(v7 = load_table(args[[2L]]), seed144 = load_table(args[[3L]]))
parameters <- unique(directions$parameter)
sides <- c("Lower", "Upper")
stopifnot(length(parameters) == 14L, nrow(directions) == 56L,
          setequal(directions$environment, names(domains)), setequal(directions$side, sides),
          !anyDuplicated(directions[c("environment", "parameter", "side")]))
for (arm in names(domains)) {
  domain <- domains[[arm]]
  stopifnot(nrow(domain) == 14L, setequal(domain$parameter, parameters),
            !anyDuplicated(domain$parameter), all(domain$lower < domain$upper))
  domains[[arm]] <- domain[match(parameters, domain$parameter), ]
}

visible_values <- function(rows) {
  values <- c(rows$center, rows$inside, rows$outside)
  values[!is.na(values)]
}
reference_domain <- domains$v7
log_windows <- lapply(parameters, function(name) {
  values <- visible_values(directions[directions$parameter == name, ])
  stopifnot(all(is.finite(values)), all(values > 0))
  span <- range(log10(values))
  stopifnot(diff(span) > 0, isTRUE(all.equal(10^log10(values), values, tolerance = 1e-12)))
  span + c(-0.05, 0.05) * diff(span)
})
normalize <- function(values, bounds) {
  z <- (values - bounds[1]) / diff(bounds)
  stopifnot(all(z >= -1e-12 & z <= 1 + 1e-12),
            isTRUE(all.equal(bounds[1] + z * diff(bounds), values, tolerance = 1e-12)))
  pmax(0, pmin(1, z))
}

number <- function(x, digits = 8L) formatC(x, digits = digits, format = "g")
ink <- "#192D42"
muted <- "#4D6075"
hairline <- "#D8E2EC"
production_mark <- "#966334"
plot_x <- c(0.205, 0.553)
columns <- c(0.035, 0.605, 0.745, 0.848)
rows_y <- seq(0.757, 0.112, length.out = 14L)
page_title <- c(v7 = "V7 four-readout analysis", seed144 = "Seed144 native production")
contract <- c(v7 = "Joint optimum  |  Counts, death fraction, karyotype and 16 flow profiles",
              seed144 = "Production fit  |  Growth, karyotype and 20 flow profiles")
colors <- c(v7 = "#24547F", seed144 = "#AC531D")
points_shape <- c(v7 = 23L, seed144 = 21L)
present <- function(x) !is.na(x) & nzchar(x)

limit_label <- function(row) {
  if (row$limit == "Prediction tolerance exceeded") {
    stopifnot(present(row$readouts))
    label <- paste(tools::toTitleCase(strsplit(row$readouts, ",", fixed = TRUE)[[1]]), collapse = " + ")
    if (grepl(",", row$readouts, fixed = TRUE)) label <- paste0(label, "*")
  } else {
    label <- c("Starts at domain boundary" = "At bound", "Domain boundary" = "To bound")[[row$limit]]
  }
  if (present(row$observation_day_switches) || present(row$propagation_day_switches)) {
    label <- paste0(label, "†")
  }
  label
}

tick_values <- function(window, scale) {
  if (scale == "unit") return(seq(0, 1, by = 0.25))
  ticks <- grDevices::axisTicks(window, log = TRUE, nint = 4)
  ticks <- ticks[ticks > 0 & log10(ticks) >= window[1] & log10(ticks) <= window[2]]
  if (length(ticks) < 2L) ticks <- 10^seq(window[1], window[2], length.out = 5L)
  ticks
}

draw_row <- function(i, arm, scale) {
  name <- parameters[i]
  y <- rows_y[i]
  rows <- directions[directions$environment == arm & directions$parameter == name, ]
  rows <- rows[match(sides, rows$side), ]
  stopifnot(identical(rows$side, sides), rows$center[1] == rows$center[2],
            rows$inside[1] <= rows$center[1], rows$inside[2] >= rows$center[1])
  center <- rows$center[1]
  inside <- rows$inside
  domain <- domains[[arm]][i, ]
  bounds <- c(reference_domain$lower[i], reference_domain$upper[i])
  native_differs <- arm == "seed144" && abs(domain$lower - bounds[1]) > 1e-12
  stopifnot(isTRUE(all.equal(center, domain$center, tolerance = 1e-12)),
            all(visible_values(rows) >= domain$lower - 1e-12),
            all(visible_values(rows) <= domain$upper + 1e-12))
  window <- if (scale == "log10") log_windows[[i]] else c(0, 1)
  position <- function(values) {
    coordinate <- if (scale == "log10") log10(values) else normalize(values, bounds)
    plot_x[1] + diff(plot_x) * (coordinate - window[1]) / diff(window)
  }
  tick <- tick_values(window, scale)
  tick_x <- if (scale == "log10") position(tick) else plot_x[1] + diff(plot_x) * tick
  tick_labels <- trimws(number(tick, 4L))
  # Keep labels clear even when a logarithmic tick sequence forms a tight cluster.
  keep <- 1L
  half_width <- strwidth(tick_labels, cex = 0.68) / 2
  for (j in seq_along(tick)[-1]) {
    previous <- tail(keep, 1)
    if (tick_x[j] - half_width[j] >= tick_x[previous] + half_width[previous] + 0.008) {
      keep <- c(keep, j)
    }
  }
  if (i %% 2L == 0L) rect(0.026, y - 0.030, 0.978, y + 0.018, col = "#F3F7FA", border = NA)
  text(columns[1], y + 0.002, name, adj = 0, font = 2, cex = 0.88, col = ink)
  if (scale == "unit" && native_differs) {
    text(columns[1], y - 0.016, paste("Native min", trimws(number(domain$lower))),
         adj = 0, cex = 0.68, col = production_mark)
    x_bound <- position(domain$lower)
    rect(plot_x[1], y - 0.013, x_bound, y + 0.009, col = "#F6ECD8", border = NA)
  }
  segments(tick_x, y - 0.013, tick_x, y + 0.010, col = hairline)
  segments(plot_x[1], y - 0.013, plot_x[2], y - 0.013, col = "#90A0AF")
  text(tick_x[keep], y - 0.023, tick_labels[keep], cex = 0.68, col = muted)
  if (scale == "unit" && native_differs) {
    segments(x_bound, y - 0.011, x_bound, y + 0.010, col = production_mark, lty = 2, lwd = 1.2)
  }

  x <- position(inside)
  color <- colors[[arm]]
  segments(x[1], y, x[2], y, col = color, lwd = 2.6, lend = "butt")
  segments(x, y - 0.0046, x, y + 0.0046, lwd = 1.0, col = color)
  flagged <- present(rows$refinement_priority) & !is.na(rows$outside)
  if (any(flagged)) {
    failing <- position(rows$outside[flagged])
    segments(x[flagged], y, failing, y, col = color, lty = 2, lwd = 1.1)
    points(failing, rep(y, length(failing)), pch = 1, col = color, cex = 0.58)
  }
  points(position(center), y, pch = points_shape[[arm]], bg = color, col = "white", lwd = 0.8, cex = 0.92)

  text(columns[-1], y + 0.002, trimws(number(c(inside[1], center, inside[2]))),
       adj = 0, cex = 0.85, col = ink)
  text(columns[c(2, 4)], y - 0.015, vapply(seq_along(sides), function(j) limit_label(rows[j, ]), ""),
       adj = 0, cex = 0.72, col = muted)
}

draw_page <- function(arm, scale) {
  plot.new()
  plot.window(c(0, 1), c(0, 1))
  color <- colors[[arm]]
  raw_scale <- scale == "log10"
  title <- if (raw_scale) "Raw value on a log10 axis" else "Position in the registered V7 domain"
  rect(0.026, 0.901, 0.030, 0.971, col = color, border = NA)
  text(0.040, 0.953, "One-parameter prediction sensitivity", adj = 0, font = 2, cex = 1.65, col = ink)
  text(0.040, 0.914, page_title[[arm]], adj = 0, font = 2, cex = 1.17, col = color)
  text(0.040, 0.878, contract[[arm]], adj = 0, cex = 0.88, col = muted)
  text(0.972, 0.953, if (arm == "v7") "1 / 2" else "2 / 2", adj = 1, cex = 0.82, col = muted)

  segments(0.040, 0.845, 0.083, 0.845, col = color, lwd = 2.6, lend = "butt")
  points(0.061, 0.845, pch = points_shape[[arm]], bg = color, col = "white", cex = 0.9)
  text(0.095, 0.845, "Passing range and reference", adj = 0, cex = 0.83, col = muted)
  if (arm == "seed144") {
    segments(0.363, 0.845, 0.403, 0.845, col = color, lty = 2, lwd = 1.1)
    points(0.403, 0.845, pch = 1, col = color, cex = 0.55)
    text(0.414, 0.845, "Flagged bracket to failing probe", adj = 0, cex = 0.83, col = muted)
  }

  segments(0.026, 0.805, 0.978, 0.805, col = hairline)
  text(columns, 0.790, c("Mechanism", "Lower passing value", "Reference", "Upper passing value"),
       adj = 0, font = 2, cex = 0.83, col = ink)
  text(mean(plot_x), 0.790, title, font = 2, cex = 0.83, col = ink)
  for (i in seq_along(parameters)) draw_row(i, arm, scale)

  segments(0.026, 0.077, 0.978, 0.077, col = hairline)
  text(0.036, 0.063, "At bound = reference starts at the domain bound. To bound = the range passes up to the bound.",
       adj = 0, cex = 0.74, col = muted)
  footer <- if (raw_scale) {
    "Tick labels show raw parameter values. Each parameter uses the same log10 window on both pages."
  } else {
    "0 and 1 mark the registered V7 bounds. Position = (value - lower bound) / (upper bound - lower bound)."
  }
  text(0.036, 0.045, footer, adj = 0, cex = 0.74, col = muted)
  if (arm == "seed144") {
    text(0.036, 0.027, "* Crossing order unresolved. † Observation or propagation day changed within the bracket.",
         adj = 0, cex = 0.74, col = muted)
  }
}
draw_pdf <- function(scale, filename) {
  grDevices::cairo_pdf(file.path(args[[4L]], filename), width = 13, height = 9.6,
                       family = "sans", onefile = TRUE, bg = "white")
  on.exit(grDevices::dev.off())
  par(mar = rep(0, 4), xaxs = "i", yaxs = "i")
  for (arm in names(domains)) draw_page(arm, scale)
}
draw_pdf("log10", "prediction_tolerance_log10.pdf")
draw_pdf("unit", "prediction_tolerance_unit_interval.pdf")
