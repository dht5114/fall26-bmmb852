#!/usr/bin/env Rscript

# Plots of the enrichment results made by enrichment.r.
# ora.png       top ORA terms: fold enrichment, and beside it the change of
#               the term's genes in every donor.
# gsea.png      top GSEA terms by normalized enrichment score (NES).
# gsea_runs.png running enrichment score of a few terms along the ranked genes.
# Only terms marked as 'kept' are drawn, so that near copies do not fill the plot.

# Input sample design. Columns: sample, group and the block column.
DESIGN_FILE = "csv/design.csv"

# Input differential expression table with log2 counts per million.
DE_FILE = "csv/edger_paired.csv"

# Input enrichment results.
ORA_FILE = "results/ora.csv"
GSEA_FILE = "results/gsea.csv"
GSEA_RDS = "csv/gsea.rds"

# Design column that pairs the samples.
BLOCK = "celltype"

# Output directory and format: png or pdf.
PLOT_DIR = "plots"
FORMAT = "png"

# Number of terms drawn per direction.
TOP_TERMS = 10

# GO terms of the running score plot, separated by commas.
# Empty: the most significant term of each direction.
RUN_TERMS = ""

# Plot width in inches.
PLOT_WIDTH = 10

# --- All definitions above this line. All code below this line ---

suppressPackageStartupMessages({
  library(optparse)
  library(ggplot2)
  library(patchwork)
})

option_list = list(

  make_option(c("-d", "--design_file"), default=DESIGN_FILE, type="character",
              help="input sample design [%default]"),

  make_option(c("-c", "--de_file"), default=DE_FILE, type="character",
              help="input differential expression table [%default]"),

  make_option(c("-o", "--ora"), default=ORA_FILE, type="character",
              help="input ORA table [%default]"),

  make_option(c("-g", "--gsea"), default=GSEA_FILE, type="character",
              help="input GSEA table [%default]"),

  make_option(c("-r", "--rds"), default=GSEA_RDS, type="character",
              help="input GSEA object [%default]"),

  make_option(c("-b", "--block"), default=BLOCK, type="character",
              help="design column that pairs the samples [%default]"),

  make_option(c("-p", "--plots"), default=PLOT_DIR, type="character",
              help="output directory [%default]"),

  make_option(c("-x", "--format"), default=FORMAT, type="character",
              help="output format: png or pdf [%default]"),

  make_option(c("-n", "--top"), default=TOP_TERMS, type="integer",
              help="terms per direction [%default]"),

  make_option(c("-t", "--terms"), default=RUN_TERMS, type="character",
              help="GO terms of the running score plot [%default]"),

  make_option(c("-w", "--width"), default=PLOT_WIDTH, type="double",
              help="plot width in inches [%default]")
)
opt = parse_args(OptionParser(option_list=option_list))

# Up is red and down is blue in every plot.
UP = "#B2182B"
DOWN = "#2166AC"

theme_set(theme_minimal(base_size=11) +
          theme(panel.grid.minor=element_blank(),
                plot.title=element_text(face="bold", size=12),
                plot.subtitle=element_text(color="grey35", size=9),
                plot.title.position="plot",
                strip.text.y=element_text(angle=0, hjust=0, face="bold")))

save_plot = function(p, name, height) {
  path = file.path(opt$plots, paste0(name, ".", opt$format))
  dir.create(opt$plots, showWarnings=FALSE, recursive=TRUE)
  ggsave(path, p, width=opt$width, height=height, dpi=200, bg="white")
  cat("# Saved plot to:", path, "\n")
}

# Break long term names over lines.
wrap = function(x) vapply(strwrap(x, 46, simplify=FALSE), paste, "", collapse="\n")

# The first terms of each direction.
top_terms = function(tab) {
  tab = tab[tab$kept, ]
  tab = do.call(rbind, lapply(c("up", "down"), function(d) head(tab[tab$direction == d, ], opt$top)))
  tab$direction = factor(tab$direction, levels=c("up", "down"))
  tab
}

design = read.csv(opt$design_file, strip.white=TRUE)
groups = unique(design$group)
de = read.csv(opt$de_file, check.names=FALSE)
de = de[!duplicated(de$name), ]
rownames(de) = de$name

# The change within each donor: second group minus first group.
donors = unique(design[[opt$block]])
pick = function(g) design$sample[design$group == g][match(donors, design[[opt$block]][design$group == g])]
change = as.matrix(de[, pick(groups[2])]) - as.matrix(de[, pick(groups[1])])
colnames(change) = donors

# --- ORA ---
ora = top_terms(read.csv(opt$ora))
# Sort by p-value, best on top. A term can be in both directions.
ora$row = factor(seq_len(nrow(ora)), levels=rev(seq_len(nrow(ora))))
labels = setNames(wrap(ora$term), ora$row)
tiles = do.call(rbind, lapply(seq_len(nrow(ora)), function(i) {
  genes = strsplit(ora$genes[i], "/")[[1]]
  data.frame(row=ora$row[i], direction=ora$direction[i], donor=donors,
             change=colMeans(change[genes, , drop=FALSE]))
}))

p1 = ggplot(ora, aes(fold, row, size=count, color=-log10(padj))) +
  geom_vline(xintercept=1, linetype="dashed", color="grey50") +
  geom_point() +
  facet_grid(direction ~ ., scales="free_y", space="free_y") +
  scale_y_discrete(labels=labels) +
  scale_x_log10(breaks=c(1, 2, 4, 8, 16)) +
  scale_size_area(max_size=7, name="Genes") +
  scale_color_gradient(low="grey75", high="black", name="-log10\nadjusted p") +
  labs(x="Fold enrichment (dashed: no enrichment)", y=NULL,
       title="Over-represented GO terms",
       subtitle=sprintf("genes up or down in %s, most significant term first", groups[2])) +
  theme(strip.text.y=element_blank())

p2 = ggplot(tiles, aes(donor, row, fill=change)) +
  geom_tile(color="white", linewidth=0.6) +
  facet_grid(direction ~ ., scales="free_y", space="free_y") +
  scale_fill_gradient2(low=DOWN, mid="#F7F7F7", high=UP, name=sprintf("Mean log2\n%s / %s", groups[2], groups[1])) +
  labs(x=NULL, y=NULL, title="Change per donor", subtitle="mean of the counted genes") +
  theme(axis.text.y=element_blank(), panel.grid=element_blank(),
        axis.text.x=element_text(angle=45, hjust=1))

save_plot(p1 + p2 + plot_layout(widths=c(2, 1), guides="collect"), "ora", 1.8 + 0.36 * nrow(ora))

# --- GSEA ---
gsea = top_terms(read.csv(opt$gsea))
gsea = gsea[order(gsea$NES), ]
gsea$row = factor(gsea$id, levels=gsea$id)
labels = setNames(wrap(gsea$term), gsea$id)
p3 = ggplot(gsea, aes(NES, row, color=direction)) +
  geom_vline(xintercept=0, color="grey50") +
  geom_segment(aes(x=0, xend=NES, yend=row), linewidth=0.7) +
  geom_point(aes(size=size)) +
  scale_y_discrete(labels=labels) +
  scale_color_manual(values=c(up=UP, down=DOWN), labels=c(up="higher", down="lower"), name=paste("In", groups[2])) +
  scale_size_area(max_size=7, name="Genes in term") +
  labs(x="Normalized enrichment score", y=NULL, title="GSEA of all tested genes",
       subtitle=sprintf("the %d most significant terms per direction, at most", opt$top))
save_plot(p3, "gsea", 1.6 + 0.3 * nrow(gsea))

# --- Running scores ---
obj = readRDS(opt$rds)
ids = strsplit(opt$terms, ",")[[1]]
if (!length(ids)) ids = c(head(gsea$id[gsea$direction == "up"][order(gsea$pvalue[gsea$direction == "up"])], 1),
                          head(gsea$id[gsea$direction == "down"][order(gsea$pvalue[gsea$direction == "down"])], 1))
missing = setdiff(ids, obj@result$ID)
if (length(missing)) cat("# Not significant in GSEA, skipped:", missing, "\n")
ids = intersect(ids, obj@result$ID)
if (!length(ids)) stop("No terms left for the running score plot")

# Walk down the ranking: up at a gene of the term, in proportion to its
# statistic, and down at every other gene.
runs = do.call(rbind, lapply(ids, function(id) {
  hit = names(obj@geneList) %in% obj@geneSets[[id]]
  weight = abs(obj@geneList) * hit
  score = cumsum(weight / sum(weight) - (!hit) / sum(!hit))
  r = obj@result[id, ]
  # The peak of the curve must be the enrichment score that GSEA reported.
  peak = score[which.max(abs(score))]
  if (abs(peak - r$enrichmentScore) > 0.001) stop("Running score does not match GSEA for ", id)
  data.frame(x=seq_along(hit), hit=hit, score=score,
             direction=ifelse(r$NES > 0, "up", "down"),
             label=sprintf("%s\nNES %.2f, adjusted p %.2g, %d genes",
                           paste(strwrap(r$Description, 36), collapse="\n"), r$NES, r$p.adjust, r$setSize))
}))
runs$label = factor(runs$label, levels=unique(runs$label))
span = range(runs$score)
tick = span[1] - 0.12 * diff(span)
p4 = ggplot(runs, aes(x, score, color=direction)) +
  geom_hline(yintercept=0, color="grey50") +
  geom_line(linewidth=0.8) +
  geom_segment(data=runs[runs$hit, ], aes(xend=x, y=tick, yend=tick + 0.07 * diff(span)), color="grey20", linewidth=0.2) +
  facet_wrap(~ label, nrow=1) +
  scale_color_manual(values=c(up=UP, down=DOWN), guide="none") +
  labs(x=sprintf("Genes ranked from most raised to most lowered by %s (ticks: genes of the term)", groups[2]),
       y="Running enrichment score", title="Where the genes of a term fall in the ranking") +
  theme(strip.text=element_text(hjust=0, size=9), panel.spacing=unit(1.2, "lines"))
save_plot(p4, "gsea_runs", 4)
