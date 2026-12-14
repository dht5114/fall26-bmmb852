#!/usr/bin/env Rscript

# GO over-representation analysis (ORA) with clusterProfiler.
# Input is a differential expression table from edger.2026.r or deseq2.2026.r.
# Genes with FDR below FDR_CUTOFF and |log2FC| >= MIN_LFC are selected.
# Upregulated and downregulated genes are tested separately.
# The background (universe) is every gene in the table, i.e. the tested genes.
# Terms with BH-adjusted p-value below PADJ are reported.
# No plots are made. The outputs are tables that plotting tools can read:
#   ORA_FILE    one row per term and direction (bar, dot, lollipop, upset).
#   ZSCORE_FILE mean z-score of each term's genes per sample (heatmap).
# Z-scores use log2(x + 1) of the normalized sample columns in the table.

# Input sample design. Columns: sample, group.
DESIGN_FILE = "design.csv"

# Input differential expression table. Needs name, log2FC, FDR and sample columns.
COUNT_FILE = "csv/edger.csv"

# Output enrichment table.
ORA_FILE = "csv/ora-enrichment-terms.csv"

# Output per-term mean z-scores per sample.
ZSCORE_FILE = "csv/ora-enrichment-scores.csv"

# Column with the gene identifiers.
NAME_COL = "name"

# Identifier type of NAME_COL, as known to the OrgDb (SYMBOL, ENSEMBL, ENTREZID).
KEY_TYPE = "SYMBOL"

# Annotation package for the organism.
ORG_DB = "org.Hs.eg.db"

# GO ontology: BP, MF, CC or ALL.
ONT = "BP"

# Select genes with FDR below this cutoff.
FDR_CUTOFF = 0.05

# Select genes with at least this absolute log2 fold change.
MIN_LFC = 0

# Report terms with adjusted p-value below this cutoff.
PADJ = 0.05

# Smallest and largest GO term size tested.
MIN_SIZE = 10
MAX_SIZE = 500

# Remove redundant terms with clusterProfiler::simplify().
SIMPLIFY = FALSE

# Semantic similarity cutoff used by simplify().
SIM_CUTOFF = 0.7

# Install the optparse package automatically.
if(!require(optparse, quietly=T)){
  install.packages("optparse", repos="http://cran.us.r-project.org")
  library(optparse)
}

# Command line options.
option_list = list(

  make_option(c("-d", "--design_file"), action="store", default=DESIGN_FILE, dest="design_file", type="character",
              help="input sample design [%default]"),

  make_option(c("-c", "--count_file"), action="store", default=COUNT_FILE, dest="count_file", type="character",
              help="input differential expression table [%default]"),

  make_option(c("-o", "--output"), action="store", default=ORA_FILE, dest="ora_file", type="character",
              help="output enrichment table [%default]"),

  make_option(c("-z", "--zscore"), action="store", default=ZSCORE_FILE, dest="zscore_file", type="character",
              help="output per-term mean z-scores [%default]"),

  make_option(c("-n", "--name"), action="store", default=NAME_COL, dest="name_col", type="character",
              help="column with gene identifiers [%default]"),

  make_option(c("-k", "--keytype"), action="store", default=KEY_TYPE, dest="key_type", type="character",
              help="identifier type: SYMBOL, ENSEMBL, ENTREZID [%default]"),

  make_option(c("-g", "--orgdb"), action="store", default=ORG_DB, dest="org_db", type="character",
              help="organism annotation package [%default]"),

  make_option(c("-t", "--ont"), action="store", default=ONT, dest="ont", type="character",
              help="GO ontology: BP, MF, CC or ALL [%default]"),

  make_option(c("-f", "--fdr"), action="store", default=FDR_CUTOFF, dest="fdr", type="double",
              help="select genes with FDR below this cutoff [%default]"),

  make_option(c("-l", "--lfc"), action="store", default=MIN_LFC, dest="min_lfc", type="double",
              help="select genes with at least this absolute log2FC [%default]"),

  make_option(c("-p", "--padj"), action="store", default=PADJ, dest="padj", type="double",
              help="report terms with adjusted p-value below this cutoff [%default]"),

  make_option(c("--min_size"), action="store", default=MIN_SIZE, dest="min_size", type="integer",
              help="smallest GO term size [%default]"),

  make_option(c("--max_size"), action="store", default=MAX_SIZE, dest="max_size", type="integer",
              help="largest GO term size [%default]"),

  make_option(c("-s", "--simplify"), action="store_true", default=SIMPLIFY, dest="simplify",
              help="remove redundant GO terms"),

  make_option(c("--sim_cutoff"), action="store", default=SIM_CUTOFF, dest="sim_cutoff", type="double",
              help="similarity cutoff for --simplify [%default]")
)

# Parse the options.
opt = parse_args(OptionParser(option_list=option_list))

# Set the values from the options.
design_file = opt$design_file
count_file = opt$count_file
ora_file = opt$ora_file
zscore_file = opt$zscore_file
name_col = opt$name_col
key_type = opt$key_type
org_db = opt$org_db
ont = match.arg(opt$ont, c("BP", "MF", "CC", "ALL"))
fdr = opt$fdr
min_lfc = opt$min_lfc
padj = opt$padj
min_size = opt$min_size
max_size = opt$max_size
simplify_go = opt$simplify
sim_cutoff = opt$sim_cutoff

cat("#\n")
cat("# GO over-representation analysis with clusterProfiler\n")
cat("#\n")
cat("# https://bioconductor.org/packages/release/bioc/html/clusterProfiler.html\n")
cat("# Pass the -h flag to get help on parameters\n")

# Bioconductor libraries used by the script.
pkgs <- c("clusterProfiler", "GO.db", org_db)

# Mirrors used by the conda data package URLs.
MIRRORS <- c(BIOCONDUCTOR = "https://bioconductor.org",
             GALAXY_BIOARCHIVE = "https://bioarchive.galaxyproject.org",
             GALAXY_DEPOT = "https://depot.galaxyproject.org")

# True when the library is installed in R.
has_pkg <- function(pkg) nzchar(system.file(package = pkg))

# Post-link script of a conda data package. Empty when there is none.
# pixi skips post-link scripts, so the data in it may never have been downloaded.
stub_file <- function(pkg) {
  prefix <- Sys.getenv("CONDA_PREFIX")
  path <- file.path(prefix, "bin", paste0(".bioconductor-", tolower(pkg), "-post-link.sh"))
  if (nzchar(prefix) && file.exists(path)) path else ""
}

# Print all missing libraries with one install command, then exit.
check_pkgs <- function(pkgs) {
  miss <- pkgs[!sapply(pkgs, has_pkg) & !nzchar(sapply(pkgs, stub_file))]
  if (!length(miss)) return(invisible())
  cat("\n")
  cat("# Missing libraries:", miss, "\n")
  cat("# R in use:", R.home(), "\n")
  cat("\n")
  cat("To fix it, install the libraries with:\n")
  cat("\n")
  cat("pixi add", paste0("bioconductor-", tolower(miss)), "\n")
  cat("\n")
  quit(status = 1)
}

# Download and install the data of a conda data package, as its post-link script would.
get_data <- function(pkg) {
  cat("# Downloading annotation for", pkg, "\n")
  prefix <- Sys.getenv("CONDA_PREFIX")
  key <- sub('.*installBiocDataPackage.sh "([^"]+)".*', "\\1", paste(readLines(stub_file(pkg)), collapse = " "))
  info <- jsonlite::fromJSON(file.path(prefix, "share", "bioconductor-data-packages", "dataURLs.json"))[[key]]
  if (is.null(info)) stop("No download URL for: ", key)
  tarball <- file.path(tempdir(), info$fn)
  for (url in info$urls) {
    for (m in names(MIRRORS)) url <- sub(paste0("^", m), MIRRORS[[m]], url)
    ok <- tryCatch(download.file(url, tarball, mode = "wb", quiet = TRUE) == 0, error = function(e) FALSE)
    if (ok && unname(tools::md5sum(tarball)) == info$md5) {
      cat("# Installing", pkg, "into:", .libPaths()[1], "\n")
      install.packages(tarball, repos = NULL, type = "source", lib = .libPaths()[1], quiet = TRUE)
      return(invisible())
    }
  }
  stop("Could not download annotation for: ", pkg)
}

# Load a library. On failure, print the error and exit.
load_pkg <- function(pkg) {
  err <- tryCatch({
    suppressPackageStartupMessages(library(pkg, character.only = TRUE))
    NULL
  }, error = function(e) conditionMessage(e))
  if (is.null(err)) return(invisible())
  cat("\n")
  cat("# Failed to load library:", pkg, "\n")
  cat("# Error:", err, "\n")
  quit(status = 1)
}

check_pkgs(pkgs)
options(timeout = max(600, getOption("timeout")))
for (pkg in pkgs) if (!has_pkg(pkg)) get_data(pkg)
for (pkg in pkgs) load_pkg(pkg)

# Read the sample design.
read_design <- function(path) {
  cat("# Loading design from:", path, "\n")
  design <- read.csv(path, strip.white = TRUE, stringsAsFactors = FALSE)
  if (!all(c("sample", "group") %in% names(design))) {
    stop("Design file must have sample and group columns")
  }
  design
}

# Read the differential expression table. One row per gene name.
read_table <- function(path, name_col, design) {
  cat("# Loading differential expression table from:", path, "\n")
  tab <- read.csv(path, strip.white = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
  need <- c(name_col, "log2FC", "FDR")
  miss <- setdiff(need, names(tab))
  if (length(miss)) stop("Table is missing columns: ", paste(miss, collapse = ", "))
  miss <- setdiff(design$sample, names(tab))
  if (length(miss)) stop("Table is missing samples: ", paste(miss, collapse = ", "))
  tab$gene <- as.character(tab[[name_col]])
  tab <- tab[!is.na(tab$gene) & tab$gene != "", , drop = FALSE]
  tab <- tab[!duplicated(tab$gene), , drop = FALSE]
  tab$FDR[is.na(tab$FDR)] <- 1
  cat("# Genes with a name:", nrow(tab), "\n")
  tab
}

# Split the selected genes by direction. The universe is all tested genes.
select_genes <- function(tab, fdr, min_lfc) {
  keep <- tab$FDR < fdr & abs(tab$log2FC) >= min_lfc
  up <- tab$gene[keep & tab$log2FC > 0]
  down <- tab$gene[keep & tab$log2FC < 0]
  cat("# Selection: FDR <", fdr, "and |log2FC| >=", min_lfc, "\n")
  cat("# Upregulated genes:", length(up), "\n")
  cat("# Downregulated genes:", length(down), "\n")
  cat("# Background genes:", nrow(tab), "\n")
  list(up = up, down = down, universe = tab$gene)
}

# Run enrichGO on one gene list. Returns an empty frame when nothing is found.
run_ora <- function(genes, universe, dir) {
  cat("# Running enrichGO on", length(genes), dir, "genes\n")
  if (!length(genes)) return(data.frame())
  ego <- enrichGO(gene = genes, universe = universe, OrgDb = org_db, keyType = key_type,
                  ont = ont, pvalueCutoff = padj, qvalueCutoff = 1,
                  minGSSize = min_size, maxGSSize = max_size)
  if (is.null(ego) || !nrow(ego)) {
    cat("# Terms found for", dir, ": 0\n")
    return(data.frame())
  }
  if (simplify_go && ont != "ALL") {
    n <- nrow(ego)
    ego <- simplify(ego, cutoff = sim_cutoff)
    cat("# Simplified", dir, "terms:", n, "->", nrow(ego), "\n")
  }
  df <- as.data.frame(ego)
  cat("# Terms found for", dir, ":", nrow(df), "\n")
  df$direction <- dir
  df
}

# Convert an "a/b" ratio string to a number.
ratio_num <- function(x) {
  parts <- do.call(rbind, strsplit(x, "/"))
  as.numeric(parts[, 1]) / as.numeric(parts[, 2])
}

# Ontology of each GO id. enrichGO omits the ONTOLOGY column when a universe is set.
go_ontology <- function(df) {
  if (ont != "ALL") return(rep(ont, nrow(df)))
  if ("ONTOLOGY" %in% names(df)) return(as.character(df$ONTOLOGY))
  map <- suppressMessages(AnnotationDbi::select(GO.db::GO.db, df$ID, "ONTOLOGY", "GOID"))
  map$ONTOLOGY[match(df$ID, map$GOID)]
}

# Plot-ready columns: numeric ratios, fold enrichment, signed ratio, labels.
tidy_ora <- function(df) {
  ratio <- ratio_num(df$GeneRatio)
  bg_ratio <- ratio_num(df$BgRatio)
  sign <- ifelse(df$direction == "down", -1, 1)
  out <- data.frame(
    direction = df$direction,
    ontology = go_ontology(df),
    id = df$ID,
    description = df$Description,
    label = paste0(df$Description, " (", df$ID, ")"),
    count = df$Count,
    ratio = signif(ratio, 4),
    signed_ratio = signif(sign * ratio, 4),
    bg_ratio = signif(bg_ratio, 4),
    fold = round(ratio / bg_ratio, 3),
    GeneRatio = df$GeneRatio,
    BgRatio = df$BgRatio,
    pvalue = signif(df$pvalue, 4),
    p.adjust = signif(df$p.adjust, 4),
    qvalue = signif(df$qvalue, 4),
    neglog10_padj = round(-log10(df$p.adjust), 3),
    genes = df$geneID,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  out[order(out$direction != "up", out$p.adjust), , drop = FALSE]
}

# Gene by sample z-scores of log2(x + 1). Constant genes are dropped.
gene_zscores <- function(tab, samples) {
  mat <- log2(as.matrix(tab[, samples, drop = FALSE]) + 1)
  rownames(mat) <- tab$gene
  z <- t(scale(t(mat)))
  z[stats::complete.cases(z), , drop = FALSE]
}

# Long table of the mean z-score of each term's genes in every sample.
term_zscores <- function(z, design, ora) {
  rows <- lapply(seq_len(nrow(ora)), function(i) {
    genes <- intersect(strsplit(ora$genes[i], "/")[[1]], rownames(z))
    if (!length(genes)) return(NULL)
    means <- colMeans(z[genes, design$sample, drop = FALSE])
    data.frame(
      direction = ora$direction[i],
      ontology = ora$ontology[i],
      id = ora$id[i],
      label = ora$label[i],
      sample = design$sample,
      group = design$group,
      zscore = round(means, 3),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# Write a table, creating the directory first.
save_csv <- function(df, path) {
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  cat("# Saving", nrow(df), "rows to:", path, "\n")
  write.csv(df, path, row.names = FALSE)
}

design <- read_design(design_file)
tab <- read_table(count_file, name_col, design)
sel <- select_genes(tab, fdr, min_lfc)

cat("# Ontology:", ont, "\n")
cat("# Annotation:", org_db, "with keytype", key_type, "\n")
cat("# Term size:", min_size, "to", max_size, "\n")
cat("# Term cutoff: p.adjust <", padj, "\n")

res <- rbind(run_ora(sel$up, sel$universe, "up"),
             run_ora(sel$down, sel$universe, "down"))
if (!nrow(res)) stop("No enriched GO terms found")
ora <- tidy_ora(res)

cat("# Computing per-term mean z-scores\n")
z <- gene_zscores(tab, design$sample)
zs <- term_zscores(z, design, ora)

save_csv(ora, ora_file)
save_csv(zs, zscore_file)
