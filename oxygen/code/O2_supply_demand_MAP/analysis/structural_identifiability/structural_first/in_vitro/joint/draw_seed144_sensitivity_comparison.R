args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
table <- read.delim(args[[1]], stringsAsFactors = FALSE)
stopifnot(nrow(table) == 56L, length(unique(table$parameter)) == 14L)

flow <- "#007C91"
count <- "#A34523"
death <- "#893B94"
karyotype <- "#376B49"
boundary <- "#54657A"
supply <- "#946900"
readout_colors <- c(count = count, death = death, karyotype = karyotype, flow = flow)
tick_values <- c(0, 0.5, 1, 2, 5, 10, 25, 50, 100, 250, 500, 1000, 2500, 5000)
scaled <- function(x) log10(1 + abs(x))
limit <- max(scaled(c(table$inside_pct, table$outside_pct)), na.rm = TRUE)
ticks <- tick_values[scaled(tick_values) <= limit + 0.06]
parameters <- rev(unique(table$parameter))

grDevices::svg(args[[2]], width = 12, height = 8.5, family = "sans")
par(mfrow = c(1, 2), mar = c(6, 8, 3, 1), oma = c(3.2, 0, 3, 0), xaxs = "i")
for (side in c("Lower", "Upper")) {
  rows <- table[table$side == side, ]
  y <- match(rows$parameter, parameters)
  seed <- rows$reference == "Production seed144"
  y <- y + ifelse(seed, -0.17, 0.17)
  color <- unname(readout_colors[rows$readout])
  color[grepl("domain boundary", rows$limit, ignore.case = TRUE)] <- boundary
  color[rows$limit == "Infeasible donor supply"] <- supply
  plot(NA, xlim = c(-0.06, limit + 0.07), ylim = c(0.45, length(parameters) + 0.55),
       axes = FALSE, xlab = "", ylab = "",
       main = if (side == "Lower") "Decrease each parameter" else "Increase each parameter")
  abline(h = seq_along(parameters), col = "#F1F3F6")
  abline(v = scaled(ticks), col = "#E1E6EC")
  axis(1, at = scaled(ticks), labels = paste0(ticks, "%"), cex.axis = 0.7, las = 2)
  axis(2, at = seq_along(parameters), labels = parameters, las = 2, tick = FALSE, cex.axis = 0.8)
  finite_outside <- is.finite(rows$outside_pct)
  segments(scaled(rows$inside_pct[finite_outside]), y[finite_outside],
           scaled(rows$outside_pct[finite_outside]), y[finite_outside],
           col = color[finite_outside], lwd = 2)
  points(scaled(rows$inside_pct), y, col = color, pch = ifelse(seed, 17, 16), cex = 1.05)
  if (side == "Lower") {
    legend("bottom", inset = -0.23, xpd = NA, horiz = TRUE, bty = "n", cex = 0.78,
           legend = c("V7 joint optimum", "Production seed144"), pch = c(16, 17), col = "#25364C")
  } else {
    present <- c(readout_colors[intersect(names(readout_colors), table$readout)],
                 "domain boundary" = boundary)
    if (any(table$limit == "Infeasible donor supply")) {
      present <- c(present, "donor supply" = supply)
    }
    legend("bottom", inset = -0.23, xpd = NA, horiz = TRUE, bty = "n", cex = 0.72,
           legend = names(present), pch = 15, col = present)
  }
}
mtext("One-parameter prediction tolerance at two reference points", side = 3,
      outer = TRUE, line = 1, font = 2, cex = 1.2)
mtext("Absolute percentage change from each reference. Segments span the sampled pass–fail bracket.",
      side = 1, outer = TRUE, line = 0.75, cex = 0.82)
invisible(dev.off())
