args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, endsWith(tolower(args[[2L]]), ".pdf"))
direction <- read.delim(args[[1L]], stringsAsFactors = FALSE)
parameters <- unique(direction$parameter)
native <- "seed144_refinement_priority" %in% names(direction)
refined <- "seed144_day_switch" %in% names(direction)
stopifnot(
  length(parameters) == 14L,
  nrow(direction) == 28L,
  !anyDuplicated(direction[c("parameter", "side")]),
  setequal(direction$side, c("Lower", "Upper"))
)

references <- data.frame(
  prefix = c("v7_", "seed144_"),
  label = c("V7 joint optimum", if (native) "Seed144 native production" else "Production seed144"),
  color = c("#24547F", "#AC531D"),
  marker = c(23L, 21L),
  offset = c(0.24, -0.04)
)
number <- function(x) sprintf("%.5g", x)
axis_color <- "#8190A0"
boundary_labels <- c("Starts at domain boundary" = "At bound", "Domain boundary" = "To bound",
                     "Infeasible donor supply" = "Supply", "Scan incomplete" = "Open",
                     "Numerical failure" = "Unverified", "Observation coverage changed" = "Unverified")

left <- if (native) -0.34 else -0.26
reference_x <- if (native) 1.19 else 1.11
xlim <- c(left - 0.03, reference_x + 0.23)
grDevices::cairo_pdf(args[[2L]], width = if (native) 13 else 11.8, height = if (native) 10.15 else 9.7,
                     family = "sans", bg = "white")
par(mar = rep(0, 4), xaxs = "i", yaxs = "i")
plot.new()
plot.window(xlim = xlim, ylim = c(if (native) -0.23 else 0.3, if (native) 16.7 else 16.28))

if (native) {
  text(left, 16.43, "Prediction tolerance in the two native environments",
       adj = 0, font = 2, cex = 1.05, col = "#192D42")
}
text(left, 15.93, "Mechanism", adj = 0, font = 2, cex = 0.78, col = "#192D42")
text(0.5, 15.93, "Parameter value   /   Shared scale within each row",
     font = 2, cex = 0.78, col = "#192D42")
text(reference_x, 15.93, "Reference value", adj = 0, font = 2, cex = 0.76, col = "#192D42")

for (i in seq_along(parameters)) {
  parameter <- parameters[i]
  y <- 15.08 - i
  rows <- direction[direction$parameter == parameter, ]
  rows <- rows[match(c("Lower", "Upper"), rows$side), ]
  ranges <- vapply(references$prefix, function(prefix) rows[[paste0(prefix, "inside")]], numeric(2L))
  centers <- vapply(references$prefix, function(prefix) {
    values <- rows[[paste0(prefix, "center")]]
    stopifnot(is.finite(values[1L]), values[1L] == values[2L])
    values[1L]
  }, numeric(1L))
  stopifnot(all(is.finite(ranges)), all(ranges[1L, ] <= centers), all(centers <= ranges[2L, ]))
  outside <- matrix(NA_real_, nrow = 2, ncol = 2)
  flagged <- matrix(FALSE, nrow = 2, ncol = 2)
  if (native) {
    outside <- vapply(references$prefix, function(p) as.numeric(rows[[paste0(p, "outside")]]), numeric(2L))
    flagged <- vapply(references$prefix, function(p) {
      priority <- rows[[paste0(p, "refinement_priority")]]
      !is.na(priority) & nzchar(priority)
    }, logical(2L))
  }
  limits <- range(c(ranges, outside[flagged]), na.rm = TRUE)
  stopifnot(diff(limits) > 0)
  all_positive <- limits[1L] > 0
  limits <- limits + c(-0.035, 0.035) * diff(limits)
  position <- function(value) (value - limits[1L]) / diff(limits)
  ticks <- pretty(limits, n = 4L)
  ticks <- ticks[ticks >= limits[1L] & ticks <= limits[2L]]
  if (native && all_positive) ticks <- ticks[ticks > 0]
  if (length(ticks) < 2L) ticks <- range(ranges)

  if (i %% 2L == 0L) {
    rect(xlim[1L] + 0.01, y - 0.51, xlim[2L] - 0.01, y + 0.48, col = "#F5F8FB", border = NA)
  }
  text(left, y + 0.1, parameter, adj = 0, font = 2, cex = 0.82, col = "#21384D")
  segments(position(ticks), y - 0.22, position(ticks), y + 0.4, col = "#E1E8EF")
  segments(0, y - 0.22, 1, y - 0.22, col = axis_color)
  segments(position(ticks), y - 0.22, position(ticks), y - 0.28, col = axis_color)
  text(position(ticks), y - 0.4, number(ticks), col = "#46586B", cex = 0.72)

  for (j in seq_len(nrow(references))) {
    reference <- references[j, ]
    lane <- y + reference$offset
    ends <- position(ranges[, j])
    limit <- rows[[paste0(reference$prefix, "limit")]]
    readout <- rows[[paste0(reference$prefix, if (native) "readouts" else "readout")]]
    crossing <- limit == "Prediction tolerance exceeded"
    labels <- unname(boundary_labels[limit])
    labels[crossing] <- tools::toTitleCase(readout[crossing])
    multiple <- grepl(",", labels, fixed = TRUE)
    labels[multiple] <- if (refined) {
      vapply(strsplit(readout[multiple], ",", fixed = TRUE), function(readouts) {
        paste(tools::toTitleCase(readouts), collapse = " + ")
      }, character(1L))
    } else "Multiple"
    stopifnot(!anyNA(labels), all(nzchar(labels)))
    hit_bound <- labels %in% c("At bound", "To bound")
    segments(ends[1L], lane, ends[2L], lane, col = reference$color, lwd = 2.6, lend = "butt")
    label_x <- ends
    bracket <- flagged[, j] & is.finite(outside[, j])
    if (any(bracket)) {
      outer <- position(outside[bracket, j])
      segments(ends[bracket], lane, outer, lane, col = reference$color, lty = 2, lwd = 1.25)
      points(outer, rep(lane, length(outer)), pch = 1, col = reference$color, cex = 0.47)
      label_x[bracket] <- outer
    }
    labels[flagged[, j]] <- paste0(labels[flagged[, j]], "*")
    if (refined && reference$prefix == "seed144_") {
      switch <- tolower(rows$seed144_day_switch) == "true"
      labels[switch] <- paste0(labels[switch], "†")
    }
    if (any(hit_bound)) {
      segments(ends[hit_bound], lane - 0.115, ends[hit_bound], lane + 0.115,
               col = reference$color, lwd = 1.1)
    }
    points(position(centers[j]), lane, pch = reference$marker, bg = reference$color,
           col = "#FFFFFF", cex = 0.89, lwd = 0.8)
    text(label_x[1L] - 0.018, lane, labels[1L], adj = 1, col = "#34495E", cex = 0.67)
    text(label_x[2L] + 0.018, lane, labels[2L], adj = 0, col = "#34495E", cex = 0.67)
    text(reference_x, lane, number(centers[j]), col = reference$color, adj = 0, cex = 0.73)
  }
}

key_x <- c(left, 0.23)
segments(key_x, 15.48, key_x + 0.08, 15.48, col = references$color, lwd = 2.6)
for (j in seq_len(nrow(references))) {
  points(key_x[j] + 0.04, 15.48, pch = references$marker[j], bg = references$color[j],
         col = "white", cex = 0.89, lwd = 0.8)
  text(key_x[j] + 0.105, 15.48, references$label[j], adj = 0, cex = 0.84, col = "#192D42")
}
segments(0.76, 15.48, 0.84, 15.48, col = axis_color, lwd = 2.3)
segments(0.84, 15.36, 0.84, 15.60, col = axis_color, lwd = 1.1)
text(0.865, 15.48, "Domain boundary", adj = 0, cex = 0.84, col = "#192D42")
key <- if (refined) {
  "+  -  crossing order unresolved"
} else if (native) {
  "Multiple  -  competing readouts at first failing probe"
} else {
  "Count / Flow  -  first readout beyond tolerance"
}
text(left, 14.94, key, adj = 0, cex = 0.75, col = "#34495E")
text(0.32, 14.94, "At bound  -  reference starts at the bound", adj = 0, cex = 0.75, col = "#34495E")
text(0.84, 14.94, "To bound  -  passes up to the bound", adj = 0, cex = 0.75, col = "#34495E")
if (native) {
  bracket_key <- if (refined) {
    "Solid  -  sampled passing range   /   Dashed and *  -  bracket with unresolved detail   /   †  -  day switch between bracket probes"
  } else {
    "Solid  -  sampled passing range   /   Dashed and *  -  bracket flagged for refinement"
  }
  text(left, 0.25, bracket_key, adj = 0, cex = 0.74, col = "#34495E")
  text(left, -0.04, "Seed144 growth tolerance is log(1.05) per day. Each row has its own natural-scale axis.",
       adj = 0, cex = 0.74, col = "#34495E")
}
invisible(dev.off())
