#!/usr/bin/env Rscript

# Three checks of how robust a two group RNA-Seq experiment is.
# 1. Correlation between samples, within and between the groups.
# 2. Drop one sample at a time, and count how many of the original
#    differentially expressed (DE) genes are found again in the same direction.
# 3. Assign the samples to the wrong groups in every possible balanced way,
#    and count the DE genes. A real effect should leave almost none.
# The test is the edgeR quasi-likelihood F-test, as in src/edger.r.

# Input sample design. Columns: sample, group.
DESIGN_FILE = "csv/design.csv"

# Input raw counts. Columns: id and one per sample.
COUNT_FILE = "csv/gene_counts.csv"

# Output table, one row per analysis.
OUTPUT_FILE = "results/robustness.csv"

# FDR cutoff of the DE genes.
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
              help="input raw counts [%default]"),

  make_option(c("-o", "--output"), default=OUTPUT_FILE, type="character",
              help="output table [%default]"),

  make_option(c("-f", "--fdr"), default=FDR_CUTOFF, type="double",
              help="FDR cutoff [%default]")
)
opt = parse_args(OptionParser(option_list=option_list))

design = read.csv(opt$design_file, strip.white=TRUE)
counts = read.csv(opt$count_file, check.names=FALSE, strip.white=TRUE)
mat = round(as.matrix(counts[, design$sample]))
rownames(mat) = counts$id
group = factor(design$group, levels=unique(design$group))
if (nlevels(group) != 2) stop("Design must contain exactly two groups")

# The DE genes: a vector with the direction of the change, named by gene.
find_de = function(mat, group) {
  dge = DGEList(mat, group=group)
  dge = dge[filterByExpr(dge), , keep.lib.sizes=FALSE]
  dge = normLibSizes(dge)
  model = model.matrix(~group)
  dge = estimateDisp(dge, model)
  tab = topTags(glmQLFTest(glmQLFit(dge, model), coef=2), n=Inf)$table
  tab = tab[tab$FDR < opt$fdr, ]
  setNames(sign(tab$logFC), rownames(tab))
}

# Check 1: correlation of the log counts.
dge = DGEList(mat, group=group)
dge = normLibSizes(dge[filterByExpr(dge), , keep.lib.sizes=FALSE])
r = cor(cpm(dge, log=TRUE))
same = outer(group, group, "==")
up = upper.tri(r)
cat("# Correlation between samples (log counts per million)\n")
print(round(r, 3))
cat(sprintf("# Within groups: %.3f to %.3f\n", min(r[same & up]), max(r[same & up])))
cat(sprintf("# Between groups: %.3f to %.3f\n", min(r[!same & up]), max(r[!same & up])))

# The original result.
full = find_de(mat, group)
out = data.frame(check="original", detail="all samples", de_genes=length(full), recovered=length(full))

# Check 2: leave out one sample.
for (i in seq_len(ncol(mat))) {
  de = find_de(mat[, -i], group[-i])
  shared = intersect(names(de), names(full))
  out[nrow(out) + 1, ] = list("leave one out", paste("without", design$sample[i]),
                              length(de), sum(de[shared] == full[shared]))
}

# Check 3: every balanced split that differs from the true one.
# The first sample stays in the first group, so that no split is counted twice.
first = which(group == levels(group)[1])
splits = combn(seq_len(ncol(mat)), length(first), simplify=FALSE)
if (length(first) * 2 == ncol(mat)) splits = Filter(function(s) 1 %in% s, splits)
for (s in splits) {
  if (setequal(s, first)) next
  wrong = factor(ifelse(seq_len(ncol(mat)) %in% s, "A", "B"))
  de = find_de(mat, wrong)
  out[nrow(out) + 1, ] = list("wrong groups",
    paste(paste(design$sample[s], collapse="+"), "vs", paste(design$sample[-s], collapse="+")),
    length(de), NA)
}
out$recovered_percent = round(100 * out$recovered / length(full), 1)

cat("# DE genes with FDR <", opt$fdr, "\n")
print(out, row.names=FALSE, right=FALSE)
dir.create(dirname(opt$output), showWarnings=FALSE, recursive=TRUE)
write.csv(out, opt$output, row.names=FALSE, quote=FALSE)
cat("# Saved table to:", opt$output, "\n")
