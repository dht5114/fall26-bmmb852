#!/usr/bin/env Rscript

# How far can the enrichment results be trusted?
# 1. Recompute every ORA p-value with a plain hypergeometric test.
# 2. Run ORA on random gene lists of the same size. Few terms should pass.
# 3. Change one choice at a time (background, fold change cutoff, model of
#    the differential expression) and count the terms.
# 4. Repeat GSEA with other random seeds.
# 5. Look up the positive control, a term the treatment must affect.
# Terms are counted before redundant ones are removed.

# Input differential expression tables: paired model, and course script.
DE_FILE = "csv/edger_paired.csv"
COURSE_FILE = "csv/edger_course.csv"

# Input enrichment results to check.
ORA_FILE = "results/ora.csv"
GSEA_FILE = "results/gsea.csv"

# Output table.
OUTPUT_FILE = "results/checks.csv"

# Same settings as enrichment.r.
ORG_DB = "org.Hs.eg.db"
ONT = "BP"
FDR_CUTOFF = 0.05
MIN_LFC = 1
PADJ = 0.05
MIN_SIZE = 10
MAX_SIZE = 500

# Number of random gene lists.
N_RANDOM = 200

# Random seeds used to repeat GSEA.
SEEDS = 1:10

# Positive control: response to glucocorticoid (dexamethasone is one).
CONTROL = "GO:0051384"

# --- All definitions above this line. All code below this line ---

suppressPackageStartupMessages({
  library(optparse)
  library(fgsea)
  library(ORG_DB, character.only=TRUE)
})

option_list = list(

  make_option(c("-c", "--de_file"), default=DE_FILE, type="character",
              help="table of the paired model [%default]"),

  make_option(c("-u", "--course"), default=COURSE_FILE, type="character",
              help="table of the course script [%default]"),

  make_option(c("-o", "--output"), default=OUTPUT_FILE, type="character",
              help="output table [%default]"),

  make_option(c("-f", "--fdr"), default=FDR_CUTOFF, type="double",
              help="FDR cutoff of the ORA genes [%default]"),

  make_option(c("-l", "--lfc"), default=MIN_LFC, type="double",
              help="smallest absolute log2 fold change of the ORA genes [%default]")
)
opt = parse_args(OptionParser(option_list=option_list))

read_de = function(path) {
  de = read.csv(path, check.names=FALSE)
  de[!duplicated(de$name), ]
}
de = read_de(opt$de_file)
course = read_de(opt$course)

# The genes of every GO term, as a list.
db = get(ORG_DB)
go = suppressMessages(AnnotationDbi::select(db, keys(db, "SYMBOL"), c("GOALL", "ONTOLOGYALL"), "SYMBOL"))
go = unique(go[go$ONTOLOGYALL %in% ONT, c("GOALL", "SYMBOL")])
sets = split(go$SYMBOL, go$GOALL)

# ORA from first principles. P(overlap >= observed) if the genes were drawn
# at random from the background.
ora = function(genes, background) {
  background = intersect(background, go$SYMBOL)
  genes = intersect(genes, background)
  inside = go[go$SYMBOL %in% background, ]
  size = table(inside$GOALL)
  count = table(factor(inside$GOALL[inside$SYMBOL %in% genes], levels=names(size)))
  # Only terms of a permitted size, with at least one selected gene, are tested.
  use = size >= MIN_SIZE & size <= MAX_SIZE & count > 0
  p = phyper(count[use] - 1, size[use], length(background) - size[use], length(genes), lower.tail=FALSE)
  data.frame(id=names(size)[use], pvalue=as.numeric(p), padj=p.adjust(p, "BH"))
}
select_genes = function(tab, dir, lfc) {
  tab$name[tab$FDR < opt$fdr & abs(tab$log2FC) >= lfc & sign(tab$log2FC) == (if (dir == "up") 1 else -1)]
}
out = data.frame()
add = function(check, up, down) {
  out[nrow(out) + 1, c("check", "up", "down")] <<- list(check, up, down)
}
n_terms = function(tab, background, lfc) {
  sapply(c("up", "down"), function(d) sum(ora(select_genes(tab, d, lfc), background)$padj < PADJ))
}

# Check 1.
saved = read.csv(ORA_FILE)
same = sapply(c("up", "down"), function(d) {
  mine = ora(select_genes(de, d, opt$lfc), de$name)
  s = saved[saved$direction == d, ]
  m = mine[match(s$id, mine$id), ]
  setequal(mine$id[mine$padj < PADJ], s$id) && all(abs(log10(m$pvalue) - log10(s$pvalue)) < 0.001)
})
add("ORA matches a hypergeometric test", same["up"], same["down"])

# Check 2.
set.seed(1)
pool = intersect(de$name, go$SYMBOL)
for (d in c("up", "down")) {
  n = length(intersect(select_genes(de, d, opt$lfc), pool))
  found = replicate(N_RANDOM, sum(ora(sample(pool, n), de$name)$padj < PADJ))
  cat(sprintf("# %d random lists of %d genes: %d lists (%.1f%%) give any term, largest number %d\n",
              N_RANDOM, n, sum(found > 0), 100 * mean(found > 0), max(found)))
  if (d == "up") random_up = found else random_down = found
}
add("random lists with any term (%)", 100 * mean(random_up > 0), 100 * mean(random_down > 0))

# Check 3.
t = n_terms(de, de$name, opt$lfc); add("ORA terms, as reported", t[1], t[2])
t = n_terms(de, keys(db, "SYMBOL"), opt$lfc); add("ORA terms, background: all annotated genes", t[1], t[2])
t = n_terms(de, de$name, 0); add("ORA terms, no fold change cutoff", t[1], t[2])
t = n_terms(course, course$name, opt$lfc); add("ORA terms, unpaired model", t[1], t[2])

# Check 4.
gsea = read.csv(GSEA_FILE)
rank = sort(setNames(de$stat, de$name), decreasing=TRUE)
runs = lapply(SEEDS, function(s) {
  set.seed(s)
  r = fgseaMultilevel(sets, rank, minSize=MIN_SIZE, maxSize=MAX_SIZE, eps=0,
                      BPPARAM=BiocParallel::SerialParam())
  r[!is.na(r$padj) & r$padj < PADJ, ]
})
n_up = sapply(runs, function(r) sum(r$NES > 0))
n_down = sapply(runs, function(r) sum(r$NES < 0))
add("GSEA terms, as reported", sum(gsea$NES > 0), sum(gsea$NES < 0))
add("GSEA terms, fewest over the seeds", min(n_up), min(n_down))
add("GSEA terms, most over the seeds", max(n_up), max(n_down))
always = table(unlist(lapply(runs, function(r) r$pathway)))
always = names(always)[always == length(SEEDS)]
add("GSEA terms reported that pass with every seed",
    sum(gsea$id[gsea$NES > 0] %in% always), sum(gsea$id[gsea$NES < 0] %in% always))

# Terms found by both methods, in the same direction.
both = sapply(c("up", "down"), function(d)
  length(intersect(saved$id[saved$direction == d], gsea$id[gsea$direction == d])))
add("terms found by both ORA and GSEA", both["up"], both["down"])

# Check 5.
control = merge(saved[saved$id == CONTROL, c("direction", "term", "count", "fold", "padj")],
                gsea[gsea$id == CONTROL, c("direction", "NES", "padj")],
                by="direction", suffixes=c("_ora", "_gsea"), all=TRUE)
cat("# Positive control\n")
print(control, row.names=FALSE)
cat("# The control passes with", sum(sapply(runs, function(r) CONTROL %in% r$pathway)), "of", length(SEEDS), "GSEA seeds\n")

cat("# Checks (1 is true, 0 is false)\n")
print(out, row.names=FALSE, right=FALSE)
dir.create(dirname(opt$output), showWarnings=FALSE, recursive=TRUE)
write.csv(out, opt$output, row.names=FALSE)
cat("# Saved table to:", opt$output, "\n")
