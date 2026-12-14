#!/usr/bin/env Rscript

# Functional enrichment of a differential expression table, with
# clusterProfiler and Gene Ontology (GO) terms, in two ways.
#
# ORA  (over-representation): genes that pass the FDR and fold change cutoffs,
#      up and down tested separately, against all tested genes as background.
# GSEA (gene set enrichment): all tested genes, ranked by the signed statistic.
#      No cutoff is applied to the genes.
#
# GO terms overlap a lot. In each result, of terms that are more alike than
# SIM_CUTOFF only the one with the lowest p-value is marked as 'kept'.

# Input differential expression table. Columns: name, log2FC, stat, FDR.
DE_FILE = "csv/edger_paired.csv"

# Output tables.
ORA_FILE = "results/ora.csv"
GSEA_FILE = "results/gsea.csv"

# Output for plotting: the complete GSEA result as an R object.
GSEA_RDS = "csv/gsea.rds"

# Annotation package of the organism. Genes are matched by symbol.
ORG_DB = "org.Hs.eg.db"

# GO ontology: BP, MF or CC.
ONT = "BP"

# Genes selected for ORA: FDR below, and absolute log2 fold change at least.
FDR_CUTOFF = 0.05
MIN_LFC = 1

# Terms reported: adjusted p-value below.
PADJ = 0.05

# Smallest and largest GO term tested.
MIN_SIZE = 10
MAX_SIZE = 500

# Semantic similarity above which two terms are called redundant.
SIM_CUTOFF = 0.6

# Random seed of GSEA, which estimates p-values by sampling.
SEED = 42

# --- All definitions above this line. All code below this line ---

suppressPackageStartupMessages({
  library(optparse)
  library(clusterProfiler)
})

option_list = list(

  make_option(c("-c", "--de_file"), default=DE_FILE, type="character",
              help="input differential expression table [%default]"),

  make_option(c("-o", "--ora"), default=ORA_FILE, type="character",
              help="output ORA table [%default]"),

  make_option(c("-g", "--gsea"), default=GSEA_FILE, type="character",
              help="output GSEA table [%default]"),

  make_option(c("-r", "--rds"), default=GSEA_RDS, type="character",
              help="output GSEA object for plotting [%default]"),

  make_option(c("--orgdb"), default=ORG_DB, type="character",
              help="organism annotation package [%default]"),

  make_option(c("-t", "--ont"), default=ONT, type="character",
              help="GO ontology: BP, MF or CC [%default]"),

  make_option(c("-f", "--fdr"), default=FDR_CUTOFF, type="double",
              help="FDR cutoff of the ORA genes [%default]"),

  make_option(c("-l", "--lfc"), default=MIN_LFC, type="double",
              help="smallest absolute log2 fold change of the ORA genes [%default]"),

  make_option(c("-p", "--padj"), default=PADJ, type="double",
              help="adjusted p-value cutoff of the terms [%default]"),

  make_option(c("--sim"), default=SIM_CUTOFF, type="double",
              help="similarity above which terms are redundant [%default]"),

  make_option(c("-s", "--seed"), default=SEED, type="integer",
              help="random seed of GSEA [%default]")
)
opt = parse_args(OptionParser(option_list=option_list))
suppressPackageStartupMessages(library(opt$orgdb, character.only=TRUE))

# Mark the terms that remain when redundant ones are removed.
mark_kept = function(result) {
  simple = simplify(result, cutoff=opt$sim, by="p.adjust", select_fun=min)
  result@result$ID %in% as.data.frame(simple)$ID
}

# "12/345" to a number.
ratio = function(x) sapply(strsplit(x, "/"), function(p) as.numeric(p[1]) / as.numeric(p[2]))

save_csv = function(tab, path) {
  dir.create(dirname(path), showWarnings=FALSE, recursive=TRUE)
  write.csv(tab, path, row.names=FALSE)
  cat("# Saved", nrow(tab), "rows to:", path, "\n")
}

# Read the table. It is sorted by p-value, so the best row of a name is kept.
cat("# Loading differential expression table from:", opt$de_file, "\n")
de = read.csv(opt$de_file, check.names=FALSE)
de = de[!is.na(de$name) & de$name != "" & !duplicated(de$name), ]

# How many genes have any annotation? Only these can contribute.
annotated = suppressMessages(AnnotationDbi::select(get(opt$orgdb), de$name, c("GOALL", "ONTOLOGYALL"), "SYMBOL"))
annotated = unique(annotated$SYMBOL[annotated$ONTOLOGYALL %in% opt$ont])
cat("# Tested genes:", nrow(de), ", with a GO", opt$ont, "annotation:", length(annotated), "\n")

# ORA, once per direction.
sig = de$FDR < opt$fdr & abs(de$log2FC) >= opt$lfc
cat("# ORA genes: FDR <", opt$fdr, "and |log2FC| >=", opt$lfc, "\n")
ora = NULL
for (dir in c("up", "down")) {
  genes = de$name[sig & (if (dir == "up") de$log2FC > 0 else de$log2FC < 0)]
  res = enrichGO(genes, universe=de$name, OrgDb=opt$orgdb, keyType="SYMBOL", ont=opt$ont,
                 pvalueCutoff=opt$padj, qvalueCutoff=1, minGSSize=MIN_SIZE, maxGSSize=MAX_SIZE)
  if (is.null(res) || nrow(as.data.frame(res)) == 0) {
    cat("# ORA", dir, ":", length(genes), "genes, 0 terms\n")
    next
  }
  # Drop the terms above the cutoff, then mark the redundant ones.
  res@result = as.data.frame(res)
  kept = mark_kept(res)
  r = res@result
  cat("# ORA", dir, ":", length(genes), "genes (", sum(genes %in% annotated), "annotated ),",
      nrow(r), "terms,", sum(kept), "after removing redundant ones\n")
  ora = rbind(ora, data.frame(
    direction=dir, id=r$ID, term=r$Description, count=r$Count,
    gene_ratio=r$GeneRatio, background_ratio=r$BgRatio,
    fold=round(ratio(r$GeneRatio) / ratio(r$BgRatio), 2),
    pvalue=signif(r$pvalue, 4), padj=signif(r$p.adjust, 4), kept=kept, genes=r$geneID))
}
if (is.null(ora)) stop("No enriched terms found")
save_csv(ora, opt$ora)

# GSEA on the complete ranking. One process, so that the seed is respected.
BiocParallel::register(BiocParallel::SerialParam())
rank = sort(setNames(de$stat, de$name), decreasing=TRUE)
set.seed(opt$seed)
gsea = suppressMessages(gseGO(rank, OrgDb=opt$orgdb, keyType="SYMBOL", ont=opt$ont, eps=0, seed=TRUE,
             minGSSize=MIN_SIZE, maxGSSize=MAX_SIZE, pvalueCutoff=opt$padj, verbose=FALSE))
if (nrow(as.data.frame(gsea)) == 0) stop("No GSEA terms found")
kept = mark_kept(gsea)
g = gsea@result
cat("# GSEA:", length(rank), "ranked genes,", nrow(g), "terms (", sum(g$NES > 0), "up,", sum(g$NES < 0),
    "down ),", sum(kept), "after removing redundant ones\n")
save_csv(data.frame(
  direction=ifelse(g$NES > 0, "up", "down"), id=g$ID, term=g$Description, size=g$setSize,
  NES=round(g$NES, 3), pvalue=signif(g$pvalue, 4), padj=signif(g$p.adjust, 4), kept=kept,
  leading_edge=g$core_enrichment), opt$gsea)

dir.create(dirname(opt$rds), showWarnings=FALSE, recursive=TRUE)
saveRDS(gsea, opt$rds)
cat("# Saved GSEA object to:", opt$rds, "\n")
