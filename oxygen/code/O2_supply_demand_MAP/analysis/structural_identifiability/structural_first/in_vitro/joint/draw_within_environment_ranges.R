# Plot two sensitivity references within one fixed culture observation contract.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 5L, args[[4L]] %in% c("v7", "native"), endsWith(args[[5L]], ".pdf"))
rows <- read.delim(args[[1L]], stringsAsFactors = FALSE, na.strings = "")
domain <- read.delim(args[[2L]], stringsAsFactors = FALSE)
native <- read.delim(args[[3L]], stringsAsFactors = FALSE)
environment <- args[[4L]]
names_plot <- unique(rows$parameter)
references <- c("refit", "seed144")
sides <- c("Lower", "Upper")
stopifnot(length(names_plot) == 14L, nrow(rows) == 56L,
          !anyDuplicated(rows[c("parameter", "side", "reference")]),
          setequal(rows$side, sides), setequal(rows$reference, references))
domain <- domain[match(names_plot, domain$parameter), ]
native <- native[match(names_plot, native$parameter), ]
stopifnot(identical(domain$parameter, names_plot), identical(native$parameter, names_plot))
palette <- c(refit = "#24547F", seed144 = "#A64C19")
glyph <- c(refit = 23L, seed144 = 21L)
ink <- "#192D42"
muted <- "#4D6075"
guide <- "#DBE4ED"
family_label <- c(refit = if (environment == "v7") "V7 joint refit" else "Native production refit",
                  seed144 = "Original seed144 mechanism values")
panel_title <- if (environment == "v7") "V7 conditions" else "Seed144 native production conditions"
panel_subtitle <- if (environment == "v7") {
  "Corrected counts, death fraction, karyotype and 16 linked flow profiles"
} else {
  "Growth, karyotype and 20 flow profiles with production day selection"
}
chart <- c(0.174, 0.543)
columns <- c(0.583, 0.730, 0.846)
positions_y <- seq(0.794, 0.103, length.out = 14L)
present <- function(x) !is.na(x) & nzchar(x)
number <- function(x, digits = 8L) trimws(formatC(x, digits = digits, format = "g"))

limit_text <- function(r) {
  if (r$limit == "Prediction tolerance exceeded") {
    readouts <- strsplit(r$readouts, ",", fixed = TRUE)[[1]]
    text <- paste(tools::toTitleCase(readouts), collapse = " + ")
    if (length(readouts) > 1L) text <- paste0(text, "*")
  } else {
    status <- c("Starts at domain boundary" = "At bound", "Domain boundary" = "To bound",
                "Infeasible donor supply" = "Donor supply")
    text <- status[[r$limit]]
    if (r$limit == "Infeasible donor supply") text <- paste0(text, "*")
  }
  if (present(r$observation_day_switches) || present(r$propagation_day_switches)) text <- paste0(text, "†")
  text
}

axis_for <- function(group, j, scale) {
  values <- c(group$inside, group$center, group$outside)
  values <- values[is.finite(values)]
  bounds <- c(domain$lower[j], domain$upper[j])
  if (scale == "unit") {
    position <- function(v) {
      z <- (v - bounds[1]) / diff(bounds)
      stopifnot(all(z >= -1e-12 & z <= 1 + 1e-12),
                isTRUE(all.equal(bounds[1] + z * diff(bounds), v, tolerance = 1e-12)))
      chart[1] + diff(chart) * pmax(0, pmin(1, z))
    }
    ticks <- seq(0, 1, by = 0.25)
    return(list(position = position, ticks = chart[1] + diff(chart) * ticks, labels = number(ticks, 4L)))
  }
  stopifnot(all(values >= 0), any(values > 0))
  span <- range(log10(values[values > 0]))
  gap <- max(diff(span) * 0.055, 1e-6)
  span <- span + c(-gap, gap)
  zero <- any(values == 0)
  start <- if (zero) chart[1] + 0.05 else chart[1]
  position <- function(v) {
    stopifnot(all(v >= 0))
    positive <- v > 0
    x <- rep(chart[1], length(v))
    x[positive] <- start + (chart[2] - start) * (log10(v[positive]) - span[1]) / diff(span)
    stopifnot(isTRUE(all.equal(10^log10(v[positive]), v[positive], tolerance = 1e-12)))
    x
  }
  ticks <- grDevices::axisTicks(span, log = TRUE, nint = 4)
  ticks <- ticks[ticks > 0 & log10(ticks) >= span[1] & log10(ticks) <= span[2]]
  if (length(ticks) < 2L) ticks <- 10^seq(span[1], span[2], length.out = 4L)
  if (zero) ticks <- c(0, ticks)
  list(position = position, ticks = position(ticks), labels = number(ticks, 4L))
}

draw_row <- function(j, scale) {
  name <- names_plot[j]
  y <- positions_y[j]
  group <- rows[rows$parameter == name, ]
  axis <- axis_for(group, j, scale)
  x_ticks <- axis$ticks
  width <- strwidth(axis$labels, cex = 0.72) / 2
  keep <- 1L
  for (k in seq_along(x_ticks)[-1]) {
    previous <- tail(keep, 1L)
    if (x_ticks[k] - width[k] >= x_ticks[previous] + width[previous] + 0.006) keep <- c(keep, k)
  }
  if (j %% 2L == 0L) rect(0.024, y - 0.033, 0.978, y + 0.020, col = "#F3F7FA", border = NA)
  text(0.035, y + 0.004, name, adj = 0, font = 2, cex = 0.95, col = ink)
  if (scale == "unit" && environment == "native" && abs(native$lower[j] - domain$lower[j]) > 1e-12) {
    native_x <- axis$position(native$lower[j])
    rect(chart[1], y - 0.020, native_x, y + 0.016, col = "#F8EDD9", border = NA)
    segments(native_x, y - 0.019, native_x, y + 0.016, col = "#966334", lty = 2, lwd = 1)
    text(0.035, y - 0.011, paste("Native min", number(native$lower[j])), adj = 0, cex = 0.71, col = "#966334")
  }
  segments(x_ticks, y - 0.020, x_ticks, y + 0.016, col = guide)
  segments(chart[1], y - 0.020, chart[2], y - 0.020, col = "#91A0AE")
  text(x_ticks[keep], y - 0.028, axis$labels[keep], cex = 0.72, col = muted)
  for (k in seq_along(references)) {
    ref <- references[k]
    band <- group[group$reference == ref, ]
    band <- band[match(sides, band$side), ]
    stopifnot(identical(band$side, sides), band$center[1] == band$center[2],
              band$inside[1] <= band$center[1], band$inside[2] >= band$center[1])
    center <- band$center[1]
    lane <- y + c(0.010, -0.009)[k]
    x <- axis$position(band$inside)
    color <- palette[[ref]]
    segments(x[1], lane, x[2], lane, col = color, lwd = 2.7, lend = "butt")
    segments(x, lane - 0.0041, x, lane + 0.0041, col = color, lwd = 1)
    flagged <- present(band$refinement_priority) & !is.na(band$outside)
    if (any(flagged)) {
      outer <- axis$position(band$outside[flagged])
      segments(x[flagged], lane, outer, lane, col = color, lty = 2, lwd = 1)
      points(outer, rep(lane, length(outer)), pch = 1, cex = 0.56, col = color)
    }
    points(axis$position(center), lane, pch = glyph[[ref]], bg = color, col = "white", lwd = 0.82, cex = 0.87)
    text(columns, lane + 0.005, number(c(band$inside[1], center, band$inside[2])),
         adj = 0, cex = 0.81, col = color)
    labels <- vapply(seq_along(sides), function(i) limit_text(band[i, ]), "")
    text(columns[c(1, 3)], lane - 0.0045, labels, adj = 0, cex = 0.69, col = color)
  }
}

draw_page <- function(scale, page) {
  plot.new()
  plot.window(c(0, 1), c(0, 1))
  text(0.035, 0.961, paste("Prediction sensitivity under", panel_title), adj = 0, font = 2, cex = 1.56, col = ink)
  text(0.035, 0.932, panel_subtitle, adj = 0, cex = 0.91, col = muted)
  text(0.970, 0.961, sprintf("%d / 2", page), adj = 1, cex = 0.82, col = muted)
  for (k in seq_along(references)) {
    ref <- references[k]
    x <- c(0.035, 0.360)[k]
    segments(x, 0.891, x + 0.040, 0.891, col = palette[[ref]], lwd = 2.7, lend = "butt")
    points(x + 0.020, 0.891, pch = glyph[[ref]], bg = palette[[ref]], col = "white", cex = 0.87)
    text(x + 0.052, 0.891, family_label[[ref]], adj = 0, font = 2, cex = 0.85, col = palette[[ref]])
  }
  segments(0.024, 0.856, 0.978, 0.856, col = guide)
  text(c(0.035, columns), 0.839, c("Mechanism", "Lower passing value", "Reference", "Upper passing value"),
       adj = 0, font = 2, cex = 0.88, col = ink)
  title <- if (scale == "log10") "Raw parameter values on a log10 axis" else "Position in the registered V7 domain"
  text(mean(chart), 0.839, title, font = 2, cex = 0.88, col = ink)
  for (j in seq_along(names_plot)) draw_row(j, scale)
  segments(0.024, 0.064, 0.978, 0.064, col = guide)
  text(0.035, 0.052, "At bound = reference starts at the domain bound. To bound = the range passes up to the bound.",
       adj = 0, cex = 0.76, col = muted)
  note <- if (scale == "unit") {
    "0 and 1 mark the registered V7 bounds. Positions are linearly rescaled from the original units."
  } else {
    "Each row has a shared log10 axis. Any exact zero is shown at a separate left tick."
  }
  text(0.035, 0.035, note, adj = 0, cex = 0.76, col = muted)
  if (environment == "native") {
    text(0.035, 0.018, "Dashed extensions end at failing probes. * Crossing order unresolved. † Day switch in bracket.",
         adj = 0, cex = 0.76, col = muted)
  }
}
grDevices::cairo_pdf(args[[5L]], width = 14, height = 11.7, family = "sans", onefile = TRUE, bg = "white")
par(mar = rep(0, 4), xaxs = "i", yaxs = "i")
draw_page("log10", 1L)
draw_page("unit", 2L)
invisible(dev.off())
