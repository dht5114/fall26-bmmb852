#!/usr/bin/env Rscript

# Heatmap of genes (rows) and samples (columns) from raw counts and a design.
# Counts are normalized and variance stabilized, which puts them on a log2-like
# scale, and then each gene is turned into z-scores.
# GENES "variable" draws the most variable genes and never looks at the groups.
# GENES "de" draws genes that pass the FDR and the fold change cutoffs, split
# into higher and lower, with the log2 fold change drawn beside the rows.
# The labels are the best ranked genes that have a name, by FDR or by variance.
# Group colors are read from the 'color' column of the design file.

# Input sample design. Columns: sample, group, and optionally color.
DESIGN_FILE = "csv/design.csv"

# Input raw counts. Columns: id, name and one per sample.
COUNT_FILE = "csv/gene_counts.csv"

# Differential expression table with id, FDR and log2FC. Needed for "de".
DE_FILE = "csv/edger.csv"

# Output plot. The extension selects the format: png or pdf.
PLOT_FILE = "plots/heatmap_de.png"

# Genes to draw: de or variable.
GENES = "de"

# Keep genes with at least this many reads in as many samples as the smallest group.
MIN_COUNT = 10

# FDR cutoff of the "de" genes.
FDR_CUTOFF = 0.05

# Smallest absolute log2 fold change of the "de" genes. 1 is a two-fold change.
MIN_LFC = 1

# Number of genes drawn with "variable".
TOP_GENES = 500

# Number of gene names shown.
N_LABELS = 30

# The color scale ends at this many standard deviations.
Z_LIMIT = 2

# Plot size in inches.
PLOT_WIDTH = 7.5
PLOT_HEIGHT = 8

# --- All definitions above this line. All code below this line ---

suppressPackageStartupMessages({
  library(optparse)
  library(DESeq2)
  library(ComplexHeatmap)
  library(circlize)
})
ht_opt$message = FALSE

# Command line options.
option_list = list(

  make_option(c("-d", "--design_file"), default=DESIGN_FILE, type="character",
              help="input sample design [%default]"),

  make_option(c("-c", "--count_file"), default=COUNT_FILE, type="character",
              help="input raw counts [%default]"),

  make_option(c("-r", "--de_file"), default=DE_FILE, type="character",
              help="differential expression table, for -g de [%default]"),

  make_option(c("-o", "--output"), default=PLOT_FILE, type="character",
              help="output plot, png or pdf [%default]"),

  make_option(c("-g", "--genes"), default=GENES, type="character",
              help="genes to draw: de or variable [%default]"),

  make_option(c("-m", "--mincount"), default=MIN_COUNT, type="integer",
              help="minimum reads in the smallest group [%default]"),

  make_option(c("-f", "--fdr"), default=FDR_CUTOFF, type="double",
              help="FDR cutoff [%default]"),

  make_option(c("-l", "--lfc"), default=MIN_LFC, type="double",
              help="smallest absolute log2 fold change [%default]"),

  make_option(c("-t", "--top"), default=TOP_GENES, type="integer",
              help="number of genes drawn with -g variable [%default]"),

  make_option(c("-n", "--labels"), default=N_LABELS, type="integer",
              help="number of gene names shown [%default]"),

  make_option(c("-z", "--zlimit"), default=Z_LIMIT, type="double",
              help="end of the color scale, in standard deviations [%default]"),

  make_option(c("-w", "--width"), default=PLOT_WIDTH, type="double",
              help="plot width in inches [%default]"),

  make_option(c("--height"), default=PLOT_HEIGHT, type="double",
              help="plot height in inches [%default]")
)

opt = parse_args(OptionParser(option_list=option_list))
if (!opt$genes %in% c("de", "variable")) stop("--genes must be de or variable")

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

# Read the raw counts in the order of the design.
cat("# Loading counts from:", opt$count_file, "\n")
counts = read.csv(opt$count_file, check.names=FALSE, strip.white=TRUE)
missing = setdiff(design$sample, names(counts))
if (length(missing)) stop("Samples missing from counts: ", paste(missing, collapse=", "))
mat = round(as.matrix(counts[, design$sample]))
rownames(mat) = counts$id

# Drop the low count genes, but keep every gene of the differential expression table.
keep = rowSums(mat >= opt$mincount) >= min(table(design$group))
if (opt$genes == "de") {
  de = read.csv(opt$de_file, check.names=FALSE)
  keep = keep | rownames(mat) %in% de$id
}
mat = mat[keep, , drop=FALSE]

# Normalize and stabilize the variance, ignoring the groups.
dds = DESeqDataSetFromMatrix(mat, design["sample"], ~1)
vsd = assay(varianceStabilizingTransformation(dds, blind=TRUE))
colnames(vsd) = design$sample

# Select the genes, best first.
if (opt$genes == "de") {
  if (length(groups) != 2) stop("--genes de needs exactly two groups")
  de = de[de$FDR < opt$fdr & abs(de$log2FC) >= opt$lfc, ]
  de = de[order(de$FDR, de$PValue), ]
  ids = de$id
  direction = factor(ifelse(de$log2FC > 0, "higher", "lower"), levels=c("higher", "lower"))
  size = table(direction)
  levels(direction) = sprintf("%s in %s\n%d genes", c("higher", "lower"), groups[2], as.integer(size))
  cat("# Genes with FDR <", opt$fdr, "and |log2FC| >=", opt$lfc, ":", nrow(de),
      "(", size[1], "higher,", size[2], "lower )\n")
  title = sprintf("%d genes with FDR < %s and at least a %s-fold change",
                  nrow(de), opt$fdr, format(2^opt$lfc, digits=2))
} else {
  ids = rownames(vsd)[order(-apply(vsd, 1, var))]
  ids = head(ids, opt$top)
  direction = NULL
  cat("# Most variable genes:", length(ids), "of", nrow(vsd), "\n")
  title = sprintf("%d most variable genes, chosen without using the groups", length(ids))
}
if (length(ids) < 2) stop("Fewer than two genes to draw")

# The z-score of each gene.
z = t(scale(t(vsd[ids, , drop=FALSE])))

# Label the best genes that have a name. Locus tags say little to a reader.
names = counts$name[match(ids, counts$id)]
named = which(!is.na(names) & names != "" & names != ids)
if (is.null(direction)) {
  at = head(named, opt$labels)
} else {
  # Half of the labels for each direction, or one side takes nearly all of them.
  at = unlist(lapply(split(named, direction[named]), head, opt$labels %/% 2))
}
marks = rowAnnotation(gene=anno_mark(at=at, labels=names[at],
                      labels_gp=gpar(fontsize=8, fontface="italic"), link_width=unit(6, "mm")))

# The fold change. The z-scores hide how large a change is.
lfc = NULL
if (opt$genes == "de") {
  lfc = rowAnnotation("log2 fold\nchange"=anno_barplot(de$log2FC, baseline=0, border=FALSE,
                        bar_width=1, gp=gpar(fill="grey45", col=NA), width=unit(18, "mm"),
                        axis_param=list(gp=gpar(fontsize=7))),
                      annotation_name_gp=gpar(fontsize=8), annotation_name_rot=0)
}

# The samples are clustered, then the tree is flipped, where it can be,
# to follow the order of the design. Flipping does not change the clusters.
tree = reorder(as.dendrogram(hclust(dist(t(z)))), seq_len(ncol(z)), agglo.FUN=mean)
cat("# Order of the samples:", labels(tree), "\n")

ht = Heatmap(z,
  name="z-score",
  # Purple and green, because blue and orange already stand for the groups.
  col=colorRamp2(c(-opt$zlimit, 0, opt$zlimit), c("#762A83", "#F7F7F7", "#1B7837")),
  cluster_columns=tree, column_dend_reorder=FALSE,
  row_split=direction, cluster_row_slices=FALSE, row_title_gp=gpar(fontsize=10), row_gap=unit(2, "mm"),
  show_row_names=FALSE, show_row_dend=FALSE,
  column_names_rot=0, column_names_centered=TRUE, column_names_gp=gpar(fontsize=10),
  top_annotation=HeatmapAnnotation(group=design$group, col=list(group=colors),
                                   show_annotation_name=FALSE, simple_anno_size=unit(4, "mm")),
  column_title=title, column_title_gp=gpar(fontsize=11, fontface="bold"),
  heatmap_legend_param=list(title="z-score\n(SDs from\ngene mean)"),
  use_raster=FALSE)
if (!is.null(lfc)) ht = ht + lfc
ht = ht + marks

# Write the plot.
dir.create(dirname(opt$output), showWarnings=FALSE, recursive=TRUE)
if (grepl("\\.pdf$", opt$output)) {
  pdf(opt$output, width=opt$width, height=opt$height)
} else {
  png(opt$output, width=opt$width, height=opt$height, units="in", res=200)
}
draw(ht, merge_legends=TRUE, heatmap_legend_side="left", annotation_legend_side="left",
     padding=unit(c(2, 2, 2, 4), "mm"))
invisible(dev.off())
cat("# Saved plot to:", opt$output, "\n")
