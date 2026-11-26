# Redraw the PBMC3K figure from saved aggregate tables. Requires base R.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) {
  stop("Usage: Rscript pbmc-qc-sensitivity.R [results-directory]", call. = FALSE)
}
results_dir <- if (length(args)) args[[1L]] else "results"
stem <- file.path(results_dir, "pbmc-qc-sensitivity")
distribution <- read.csv(paste0(stem, "-distributions.csv"))
retention <- read.csv(paste0(stem, "-retention.csv"))

gene_cutoffs <- sort(unique(retention$max_genes_exclusive))
mito_cutoffs <- sort(unique(retention$max_mito_pct_exclusive))
input_sizes <- unique(retention$input_barcodes)
metric_sizes <- tapply(distribution$count, distribution$metric, sum)
stopifnot(
  length(input_sizes) == 1L,
  length(metric_sizes) == 3L,
  all(metric_sizes == input_sizes),
  nrow(retention) == 9L,
  length(gene_cutoffs) == 3L,
  length(mito_cutoffs) == 3L
)

ink <- "#18272D"
secondary <- "#40525A"
rule <- "#DDE4E5"
bar_fill <- "#7F9BA6"
reference <- "#176354"
alternate <- "#566F77"
heat_colors <- colorRampPalette(c("#F0F4F3", "#B6D7CB"))(101)
common_ticks <- pretty(c(0, max(distribution$count)), n = 4)

panel_title <- function(text) {
  mtext(text, side = 3, line = 0.75, adj = 0, col = ink, font = 2, cex = 1.02)
}

plot_histogram <- function(metric, title, axis_title, ticks, labels, reference_cutoffs = NULL,
                           other_cutoffs = NULL) {
  bins <- distribution[distribution$metric == metric, ]
  plot.new()
  plot.window(
    xlim = range(c(bins$bin_start, bins$bin_end)),
    ylim = c(0, max(common_ticks) * 1.04)
  )
  abline(h = common_ticks[common_ticks > 0], col = rule, lwd = 0.65)
  rect(bins$bin_start, 0, bins$bin_end, bins$count, col = bar_fill, border = "white", lwd = 0.3)
  abline(v = other_cutoffs, col = alternate, lty = 2, lwd = 1.35)
  abline(v = reference_cutoffs, col = reference, lwd = 1.65)
  abline(h = 0, col = secondary, lwd = 0.8)
  axis(1, at = ticks, labels = labels, col = secondary, col.axis = secondary,
       lwd = 0, lwd.ticks = 0.8)
  axis(2, at = common_ticks, col = secondary, col.axis = secondary)
  mtext(axis_title, side = 1, line = 2.05, col = secondary, cex = 0.83)
  mtext("Barcodes per bin", side = 2, line = 2.35, col = secondary, las = 0, cex = 0.83)
  panel_title(title)
}

plot_retention <- function() {
  plot.new()
  plot.window(xlim = c(0.5, 3.5), ylim = c(0.5, 3.5))
  row_centres <- rev(seq_along(gene_cutoffs))
  x <- match(retention$max_mito_pct_exclusive, mito_cutoffs)
  y <- row_centres[match(retention$max_genes_exclusive, gene_cutoffs)]
  span <- diff(range(retention$retained_pct))
  intensity <- (retention$retained_pct - min(retention$retained_pct)) / max(span, 1)
  fills <- heat_colors[1L + round(100 * intensity)]
  outline <- retention$max_genes_exclusive == 2500 & retention$max_mito_pct_exclusive == 5

  rect(x - 0.47, y - 0.44, x + 0.47, y + 0.44, col = fills, border = NA)
  rect(x[outline] - 0.47, y[outline] - 0.44, x[outline] + 0.47, y[outline] + 0.44,
       col = NA, border = reference, lwd = 1.7)
  text(x, y + 0.11, sprintf("%.1f%%", retention$retained_pct), col = ink, cex = 1.1, font = 2)
  text(x, y - 0.17, format(retention$retained, big.mark = ","), col = secondary, cex = 0.8)
  axis(1, at = seq_along(mito_cutoffs), labels = paste0(mito_cutoffs, "%"),
       col.axis = secondary, lwd = 0, lwd.ticks = 0)
  axis(2, at = row_centres, labels = format(gene_cutoffs, big.mark = ","),
       col.axis = secondary, lwd = 0, lwd.ticks = 0)
  mtext("Upper mitochondrial UMI cutoff", side = 1, line = 2.05, col = secondary, cex = 0.83)
  mtext("Upper detected-gene cutoff", side = 2, line = 2.35, col = secondary, las = 0, cex = 0.83)
  panel_title("D   Barcodes retained by policy")
}

output <- paste0(stem, ".png")
png(output, width = 10, height = 8.0, units = "in", res = 240, pointsize = 12,
    bg = "white", type = if (capabilities("cairo")) "cairo" else getOption("bitmapType"))
layout(matrix(1:4, nrow = 2, byrow = TRUE))
par(
  oma = c(3.6, 0.8, 4.8, 0.8), mar = c(3.35, 4.7, 2.0, 1.15),
  mgp = c(2.3, 0.62, 0), tcl = -0.23, las = 1,
  xaxs = "i", yaxs = "i", family = "sans", cex.axis = 0.8
)
plot_histogram(
  "total_umis_log2", "A   Total UMIs", "UMIs per barcode (log scale)",
  9:14, format(2^(9:14), big.mark = ",")
)
plot_histogram(
  "detected_genes", "B   Detected genes", "Genes detected per barcode",
  c(0, 1000, 2000, 3000), c("0", "1,000", "2,000", "3,000"),
  reference_cutoffs = c(200, 2500), other_cutoffs = c(2000, 3000)
)
plot_histogram(
  "mitochondrial_umi_pct", "C   Mitochondrial UMI fraction", "Mitochondrial UMIs (% of total)",
  seq(0, 20, by = 5), paste0(seq(0, 20, by = 5), "%"),
  reference_cutoffs = 5, other_cutoffs = c(3, 10)
)
plot_retention()

mtext("Cell-level quality control in PBMC3K", side = 3, outer = TRUE, line = 2.55,
      adj = 0.012, col = ink, font = 2, cex = 1.61)
mtext(
  sprintf("Prefilter distributions and cutoff sensitivity across %s Cell Ranger-called barcodes",
          format(input_sizes, big.mark = ",")),
  side = 3, outer = TRUE, line = 1.18, adj = 0.012, col = secondary, cex = 0.92
)
mtext(
  "Solid lines and outline mark the reference (200 to <2,500 detected genes and <5% mitochondrial UMIs).",
  side = 1, outer = TRUE, line = 0.50, adj = 0.012, col = secondary, cex = 0.72
)
mtext(
  "Dashed lines mark alternate upper cutoffs at 2,000 and 3,000 genes and at 3% and 10% mitochondrial UMIs.",
  side = 1, outer = TRUE, line = 1.45, adj = 0.012, col = secondary, cex = 0.72
)
mtext(
  "UMI = unique molecular identifier. Retention uses all 2,700 called barcodes. Source: 10x Genomics PBMC3K (Cell Ranger 1.1.0).",
  side = 1, outer = TRUE, line = 2.40, adj = 0.012, col = secondary, cex = 0.72
)
invisible(dev.off())
cat("Wrote", output, "\n")
