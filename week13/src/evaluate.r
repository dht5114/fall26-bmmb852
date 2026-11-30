#!/usr/bin/env Rscript

#
# Evaluate a differential expression result against a simulation's known answer.
#
# Every gene of the simulated count matrix is classified as:
#
#   TP  changed   and FDR <  cutoff
#   FP  unchanged and FDR <  cutoff
#   TN  unchanged and FDR >= cutoff (or not tested)
#   FN  changed   and FDR >= cutoff (or not tested)
#
# Genes the method filtered out are missing from its result; they count as not
# significant, since the method did not call them. The scores are computed both
# over all simulated genes and over the genes the method tested.
#
# Run from the project root:  Rscript src/evaluate.r -r edger.csv
#

# Simulated counts with the true status of every gene.
COUNTS_FILE = "simulated_counts.csv"

# Differential expression result to evaluate (edger.csv or deseq2.csv).
RESULT_FILE = "edger.csv"

# Per-gene classification table.
OUTPUT_FILE = "results/evaluation.csv"

# Summary table, one row is appended per run.
SUMMARY_FILE = "results/summary.csv"

# FDR cutoff for calling a gene significant.
FDR_CUTOFF = 0.05

# Labels written to the summary (method name and seed).
METHOD = ""
SEED = ""

# Install the optparse package automatically.
if(!require(optparse, quietly=T)){
  install.packages("optparse", repos="http://cran.us.r-project.org")
  library(optparse)
}

# Command line options.
option_list = list(
  make_option(c("-c", "--counts"), action="store", default=COUNTS_FILE, dest="counts_file", type='character',
              help="simulated counts with a status column [%default]"),
  make_option(c("-r", "--result"), action="store", default=RESULT_FILE, dest="result_file", type='character',
              help="differential expression result with an FDR column [%default]"),
  make_option(c("-o", "--output"), action="store", default=OUTPUT_FILE, dest="output_file", type='character',
              help="per-gene classification [%default]"),
  make_option(c("-s", "--summary"), action="store", default=SUMMARY_FILE, dest="summary_file", type='character',
              help="summary table, one row appended per run [%default]"),
  make_option(c("-f", "--fdr"), action="store", default=FDR_CUTOFF, dest="fdr", type='double',
              help="FDR cutoff [%default]"),
  make_option(c("-m", "--method"), action="store", default=METHOD, dest="method", type='character',
              help="method label for the summary (default: result file name)"),
  make_option(c("-e", "--seed"), action="store", default=SEED, dest="seed", type='character',
              help="seed label for the summary [%default]")
)
opt = parse_args(OptionParser(option_list=option_list))
method = if (opt$method == "") sub("\\.csv$", "", basename(opt$result_file)) else opt$method

cat("#\n# Evaluate differential expression against the simulation\n#\n")

# Load the truth and the result.
cat("# Loading simulated counts from:", opt$counts_file, "\n")
truth = read.csv(opt$counts_file, check.names = FALSE)

cat("# Loading result from:", opt$result_file, "\n")
result = read.csv(opt$result_file, check.names = FALSE)

# Match the result to every simulated gene; untested genes get FDR = NA.
idx = match(truth$id, result$id)
tested = !is.na(idx)
fdr = result$FDR[idx]
significant = tested & !is.na(fdr) & fdr < opt$fdr
changed = truth$status == "changed"

cat("# Simulated genes:", nrow(truth), "\n")
cat("# Changed genes:", sum(changed), "\n")
cat("# Tested by the method:", sum(tested), "\n")
cat("# Significant at FDR <", opt$fdr, ":", sum(significant), "\n")

# Classify every gene.
class = ifelse(changed, ifelse(significant, "TP", "FN"), ifelse(significant, "FP", "TN"))

# Scores from the four counts.
score = function(tp, fp, tn, fn) {
  ratio = function(a, b) if (b == 0) NA else a / b
  tp = as.numeric(tp); fp = as.numeric(fp); tn = as.numeric(tn); fn = as.numeric(fn)
  mcc_den = sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
  c(TP = tp, FP = fp, TN = tn, FN = fn,
    precision = ratio(tp, tp + fp),
    recall = ratio(tp, tp + fn),
    specificity = ratio(tn, tn + fp),
    false_discovery = ratio(fp, tp + fp),
    F1 = ratio(2 * tp, 2 * tp + fp + fn),
    MCC = ratio(tp * tn - fp * fn, mcc_den))
}
counts_of = function(keep) {
  k = class[keep]
  score(sum(k == "TP"), sum(k == "FP"), sum(k == "TN"), sum(k == "FN"))
}
scores = rbind(all = counts_of(rep(TRUE, length(class))), tested = counts_of(tested))

cat("# Scores over all simulated genes and over the genes the method tested:\n")
print(round(scores, 3))

# Save the per-gene classification: id, status, filter, tested, FDR, log2FC, class.
out = data.frame(id = truth$id, status = truth$status, filter = truth$filter,
                 tested = tested, FDR = fdr, log2FC = result$log2FC[idx], class = class)
cat("# Saving per-gene classification to:", opt$output_file, "\n")
dir.create(dirname(opt$output_file), showWarnings = FALSE, recursive = TRUE)
write.csv(out, opt$output_file, row.names = FALSE, quote = FALSE)

# Append the summary row (scores over all simulated genes).
row = data.frame(method = method, seed = opt$seed, tested = sum(tested),
                 t(round(scores["all", ], 4)))
cat("# Appending summary to:", opt$summary_file, "\n")
dir.create(dirname(opt$summary_file), showWarnings = FALSE, recursive = TRUE)
write.table(row, opt$summary_file, sep = ",", row.names = FALSE, quote = FALSE,
            append = file.exists(opt$summary_file), col.names = !file.exists(opt$summary_file))
