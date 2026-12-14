#!/usr/bin/env Rscript

# Differential expression with edgeR for a paired (blocked) design.
# Every donor has one sample in each group, so the donors are added to the
# model and the treatment is compared within donors: ~ block + group.
# The first group in the design file is the reference.
# log2FC is log2(second group / first group).
# The test is the quasi-likelihood F-test, as in the course script edger.r.
# stat is the signed square root of F. It behaves like a t-statistic: the
# change relative to its uncertainty. It is used to rank genes for GSEA.
# Sample columns hold log2 counts per million (TMM normalized).

# Input sample design. Columns: sample, group and the block column.
DESIGN_FILE = "csv/design.csv"

# Input counts. Columns: id, name and one per sample.
COUNT_FILE = "csv/gene_counts.csv"

# Output differential expression table.
RESULT_FILE = "csv/edger_paired.csv"

# Design column that pairs the samples.
BLOCK = "celltype"

# Minimum count passed to filterByExpr().
MIN_COUNT = 10

# FDR cutoff reported in the summary.
FDR_CUTOFF = 0.05

# --- All definitions above this line. All code below this line ---

suppressPackageStartupMessages({
  library(optparse)
  library(edgeR)
})

option_list = list(

  make_option(c("-d", "--design_file"), default=DESIGN_FILE, type="character",
              help="input sample design [%default]"),

  make_option(c("-c", "--count_file"), default=COUNT_FILE, type="character",
              help="input counts [%default]"),

  make_option(c("-o", "--output"), default=RESULT_FILE, type="character",
              help="output table [%default]"),

  make_option(c("-b", "--block"), default=BLOCK, type="character",
              help="design column that pairs the samples [%default]"),

  make_option(c("-m", "--mincount"), default=MIN_COUNT, type="integer",
              help="minimum count passed to filterByExpr() [%default]"),

  make_option(c("-f", "--fdr"), default=FDR_CUTOFF, type="double",
              help="FDR cutoff reported in the summary [%default]")
)
opt = parse_args(OptionParser(option_list=option_list))

# Read the design. The groups keep the order of the file.
cat("# Loading design from:", opt$design_file, "\n")
design = read.csv(opt$design_file, strip.white=TRUE)
if (!all(c("sample", "group", opt$block) %in% names(design))) {
  stop("Design needs the columns sample, group and ", opt$block)
}
group = factor(design$group, levels=unique(design$group))
block = factor(design[[opt$block]])
if (nlevels(group) != 2) stop("Design must contain exactly two groups")
if (any(table(block, group) == 0)) stop("Every ", opt$block, " needs samples in both groups")

# Read the counts in the order of the design.
cat("# Loading counts from:", opt$count_file, "\n")
counts = read.csv(opt$count_file, check.names=FALSE, strip.white=TRUE)
mat = round(as.matrix(counts[, design$sample]))
rownames(mat) = counts$id

# Filter and normalize.
dge = DGEList(mat, group=group)
dge = dge[filterByExpr(dge, min.count=opt$mincount), , keep.lib.sizes=FALSE]
dge = normLibSizes(dge)
cat("# Genes tested:", nrow(dge), "of", nrow(mat), "\n")

# Fit the paired model. The last coefficient is the treatment.
model = model.matrix(~ block + group)
dge = estimateDisp(dge, model)
fit = glmQLFit(dge, model)
res = topTags(glmQLFTest(fit, coef=ncol(model)), n=Inf)$table
cat("# Model: ~", opt$block, "+ group,", levels(group)[2], "vs", levels(group)[1], "\n")

logcpm = round(cpm(dge, log=TRUE)[rownames(res), ], 4)
tab = data.frame(
  id = rownames(res),
  name = counts$name[match(rownames(res), counts$id)],
  log2FC = round(res$logFC, 4),
  stat = signif(sign(res$logFC) * sqrt(res$F), 10),
  PValue = signif(res$PValue, 4),
  FDR = signif(res$FDR, 4),
  logcpm, check.names=FALSE)

sig = tab$FDR < opt$fdr
cat("# Genes with FDR <", opt$fdr, ":", sum(sig), "(", sum(sig & tab$log2FC > 0), "up,",
    sum(sig & tab$log2FC < 0), "down )\n")

dir.create(dirname(opt$output), showWarnings=FALSE, recursive=TRUE)
write.csv(tab, opt$output, row.names=FALSE, quote=FALSE)
cat("# Saved table to:", opt$output, "\n")
