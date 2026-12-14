#!/usr/bin/env Rscript

# PCA of the samples in a count matrix, next to a plot of the variance
# explained by every component.
# Low count genes are dropped, then all remaining genes are normalized and
# variance stabilized together. Only after that are genes selected, so that
# every gene set is measured on the same scale.
# GENES "all" uses every gene. "de" and "nonde" use the genes that pass or
# fail the FDR cutoff in a differential expression table.
# Group colors are read from the 'color' column of the design file.
# The dashed line marks the variance each component would explain in
# random data: 100% / (number of samples - 1).

# Input sample design. Columns: sample, group, and optionally color.
DESIGN_FILE = "csv/design.csv"

# Input raw counts. Columns: id and one per sample.
COUNT_FILE = "csv/gene_counts.csv"

# Differential expression table with id and FDR. Needed for "de" and "nonde".
DE_FILE = "csv/edger.csv"

# Output plot. The extension selects the format: png or pdf.
PLOT_FILE = "plots/pca_all.png"

# Output table with the sample coordinates. Empty: not written.
SCORE_FILE = ""

# Genes to use: all, de or nonde.
GENES = "all"

# Keep genes with at least this many reads in as many samples as the smallest group.
MIN_COUNT = 10

# FDR cutoff that separates the "de" and "nonde" genes.
FDR_CUTOFF = 0.05

# Use only this many of the most variable genes. 0 uses all of them.
TOP_GENES = 0

# Plot width in inches. The height follows from the data.
PLOT_WIDTH = 9

# --- All definitions above this line. All code below this line ---

suppressPackageStartupMessages({
  library(optparse)
  library(DESeq2)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

# Command line options.
option_list = list(

  make_option(c("-d", "--design_file"), default=DESIGN_FILE, type="character",
              help="input sample design [%default]"),

  make_option(c("-c", "--count_file"), default=COUNT_FILE, type="character",
              help="input raw counts [%default]"),

  make_option(c("-r", "--de_file"), default=DE_FILE, type="character",
              help="differential expression table, for -g de and -g nonde [%default]"),

  make_option(c("-o", "--output"), default=PLOT_FILE, type="character",
              help="output plot, png or pdf [%default]"),

  make_option(c("-s", "--scores"), default=SCORE_FILE, type="character",
              help="output table of sample coordinates [%default]"),

  make_option(c("-g", "--genes"), default=GENES, type="character",
              help="genes to use: all, de or nonde [%default]"),

  make_option(c("-m", "--mincount"), default=MIN_COUNT, type="integer",
              help="minimum reads in the smallest group [%default]"),

  make_option(c("-f", "--fdr"), default=FDR_CUTOFF, type="double",
              help="FDR cutoff [%default]"),

  make_option(c("-t", "--top"), default=TOP_GENES, type="integer",
              help="use only the most variable genes, 0 for all [%default]"),

  make_option(c("-w", "--width"), default=PLOT_WIDTH, type="double",
              help="plot width in inches [%default]")
)

opt = parse_args(OptionParser(option_list=option_list))
if (!opt$genes %in% c("all", "de", "nonde")) stop("--genes must be all, de or nonde")

# Read the design. The groups keep the order of the file.
cat("# Loading design from:", opt$design_file, "\n")
design = read.csv(opt$design_file, strip.white=TRUE)
if (!all(c("sample", "group") %in% names(design))) stop("Design needs sample and group columns")
design$group = factor(design$group, levels=unique(design$group))
groups = levels(design$group)

# One color per group: from the design when present.
if ("color" %in% names(design)) {
  colors = setNames(design$color[match(groups, design$group)], groups)
} else {
  colors = setNames(palette.colors(length(groups) + 1, "Okabe-Ito")[-1], groups)
}
shapes = setNames(rep(c(16, 17, 15, 18), length.out=length(groups)), groups)

# Read the raw counts in the order of the design.
cat("# Loading counts from:", opt$count_file, "\n")
counts = read.csv(opt$count_file, check.names=FALSE, strip.white=TRUE)
missing = setdiff(design$sample, names(counts))
if (length(missing)) stop("Samples missing from counts: ", paste(missing, collapse=", "))
mat = round(as.matrix(counts[, design$sample]))
rownames(mat) = counts$id

# Drop the low count genes.
keep = rowSums(mat >= opt$mincount) >= min(table(design$group))
cat("# Genes with enough reads:", sum(keep), "of", nrow(mat), "\n")
mat = mat[keep, , drop=FALSE]

# Normalize and stabilize the variance on all genes, ignoring the groups.
dds = DESeqDataSetFromMatrix(mat, design["sample"], ~1)
vsd = assay(varianceStabilizingTransformation(dds, blind=TRUE))
colnames(vsd) = design$sample

# Select the genes after the transformation.
label = "genes with enough reads"
if (opt$genes != "all") {
  de = read.csv(opt$de_file, check.names=FALSE)
  if (opt$genes == "de") {
    ids = de$id[de$FDR < opt$fdr]
    label = paste("genes with FDR <", opt$fdr)
  } else {
    ids = de$id[de$FDR >= opt$fdr]
    label = paste("genes with FDR of", opt$fdr, "or more")
  }
  vsd = vsd[rownames(vsd) %in% ids, , drop=FALSE]
}
if (opt$top > 0 && opt$top < nrow(vsd)) {
  vsd = vsd[order(-apply(vsd, 1, var))[1:opt$top], ]
  label = paste("most variable", label)
}
cat("# Genes in the PCA:", nrow(vsd), "\n")

# The principal components. The last one is always zero.
pca = prcomp(t(vsd))
n = ncol(vsd) - 1
percent = 100 * pca$sdev[1:n]^2 / sum(pca$sdev[1:n]^2)
baseline = 100 / n
cat("# Variance explained (%):", sprintf("%.1f", percent), "\n")
cat("# Baseline for random data (%):", sprintf("%.1f", baseline), "\n")

scores = data.frame(design[c("sample", "group")], pca$x[, 1:n])

# Distances between samples, within and between the groups.
d = as.matrix(dist(t(vsd)))
same = outer(design$group, design$group, "==")
within = mean(d[same & upper.tri(d)])
between = mean(d[!same & upper.tri(d)])
cat(sprintf("# Mean distance between samples: within groups %.1f, between groups %.1f, ratio %.1f\n",
            within, between, between / within))

# The samples. One unit is equally long on both axes.
padx = 0.14 * diff(range(scores$PC1))
pady = max(0.15 * diff(range(scores$PC2)), 0.05 * diff(range(scores$PC1)))
xlim = range(scores$PC1) + c(-padx, padx)
ylim = range(scores$PC2) + c(-pady, pady)

theme_set(theme_minimal(base_size=11) +
          theme(panel.grid.minor=element_blank(),
                panel.grid.major=element_line(color="grey92"),
                plot.title=element_text(face="bold", size=12),
                plot.subtitle=element_text(color="grey35", size=9)))

p1 = ggplot(scores, aes(PC1, PC2, color=group, shape=group)) +
  geom_point(size=3.5) +
  geom_text_repel(aes(label=sample), color="grey20", size=3.5, box.padding=0.3, direction="x", point.size=4,
                  min.segment.length=0.6, seed=1, show.legend=FALSE) +
  scale_color_manual(values=colors) +
  scale_shape_manual(values=shapes) +
  coord_fixed(xlim=xlim, ylim=ylim, expand=FALSE, clip="off") +
  labs(x=sprintf("PC1 (%.1f%% of variance)", percent[1]),
       y=sprintf("PC2 (%.1f%%)", percent[2]),
       color=NULL, shape=NULL,
       title="Samples",
       subtitle=sprintf("%s %s", format(nrow(vsd), big.mark=","), label)) +
  theme(legend.position="top", legend.justification="left", legend.margin=margin(0, 0, 0, 0))

# The variance of every component against the random baseline.
scree = data.frame(pc=factor(paste0("PC", 1:n), levels=paste0("PC", 1:n)), percent=percent)
p2 = ggplot(scree, aes(pc, percent)) +
  geom_col(width=0.6, fill="grey55") +
  geom_hline(yintercept=baseline, linetype="dashed", color="grey20") +
  geom_text(aes(label=sprintf("%.0f", percent)), vjust=-0.4, size=3, color="grey20") +
  scale_y_continuous(limits=c(0, max(percent, baseline) * 1.12), expand=c(0, 0)) +
  labs(x=NULL, y="Variance explained (%)", title="Components",
       subtitle=sprintf("dashed: random data, %.0f%%", baseline)) +
  theme(panel.grid.major.x=element_blank())

# Fit the height to the data, so that the fixed scale leaves no empty space.
panel = opt$width * 0.66
height = min(max(panel * diff(ylim) / diff(xlim) + 1.4, 3.6), 7.5)

dir.create(dirname(opt$output), showWarnings=FALSE, recursive=TRUE)
ggsave(opt$output, p1 + p2 + plot_layout(widths=c(2.6, 1)),
       width=opt$width, height=height, dpi=200, bg="white")
cat("# Saved plot to:", opt$output, "\n")

if (nzchar(opt$scores)) {
  dir.create(dirname(opt$scores), showWarnings=FALSE, recursive=TRUE)
  scores[-(1:2)] = round(scores[-(1:2)], 3)
  write.csv(scores, opt$scores, row.names=FALSE, quote=FALSE)
  cat("# Saved sample coordinates to:", opt$scores, "\n")
}
