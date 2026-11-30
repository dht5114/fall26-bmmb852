#!/usr/bin/env Rscript

#
# Combine the evaluation summaries of several simulation runs.
#
# Reads every runs/*/summary.csv written by src/evaluate.r, stacks them into one
# table, and averages the counts and scores per method (mean and range).
#
# Run from the project root:  Rscript src/summarize_runs.r
#

# Directory with one subdirectory per run, each holding a summary.csv.
RUNS_DIR = "runs"

# Combined table, one row per method and seed.
SUMMARY_FILE = "results/summary.csv"

# Averages per method.
AVERAGE_FILE = "results/summary_by_method.csv"

# Install the optparse package automatically.
if(!require(optparse, quietly=T)){
  install.packages("optparse", repos="http://cran.us.r-project.org")
  library(optparse)
}

# Command line options.
option_list = list(
  make_option(c("-i", "--runs"), action="store", default=RUNS_DIR, dest="runs_dir", type='character',
              help="directory with one subdirectory per run [%default]"),
  make_option(c("-o", "--output"), action="store", default=SUMMARY_FILE, dest="summary_file", type='character',
              help="combined summary [%default]"),
  make_option(c("-a", "--averages"), action="store", default=AVERAGE_FILE, dest="average_file", type='character',
              help="averages per method [%default]")
)
opt = parse_args(OptionParser(option_list=option_list))

# Load every run summary.
files = list.files(opt$runs_dir, pattern = "^summary\\.csv$", recursive = TRUE, full.names = TRUE)
cat("# Loading", length(files), "run summaries from:", opt$runs_dir, "\n")
if (length(files) == 0) stop("no summary.csv found under ", opt$runs_dir)
runs = do.call(rbind, lapply(files, read.csv))
runs = runs[order(runs$method, runs$seed), ]

cat("# Saving combined summary to:", opt$summary_file, "\n")
dir.create(dirname(opt$summary_file), showWarnings = FALSE, recursive = TRUE)
write.csv(runs, opt$summary_file, row.names = FALSE, quote = FALSE)

# Mean, min and max of every numeric column, per method.
cols = c("TP", "FP", "TN", "FN", "precision", "recall", "false_discovery", "F1", "MCC")
avg = do.call(rbind, lapply(split(runs, runs$method), function(d) {
  stats = sapply(cols, function(c) c(mean = mean(d[[c]]), min = min(d[[c]]), max = max(d[[c]])))
  data.frame(method = d$method[1], runs = nrow(d), stat = rownames(stats), round(stats, 3), row.names = NULL)
}))

cat("# Averages per method over", length(unique(runs$seed)), "seeds:\n")
print(avg, row.names = FALSE)

cat("# Saving averages to:", opt$average_file, "\n")
write.csv(avg, opt$average_file, row.names = FALSE, quote = FALSE)
