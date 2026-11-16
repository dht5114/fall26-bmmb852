# Compare the salmon gene-level counts with the genome-based featureCounts
# counts of the same samples (week11), and print the genes picked out by eye
# in IGV last week.
#
# Both matrices are converted to counts per million (CPM, over the reads each
# method assigned) and averaged per group, so that the two methods and the two
# groups can be compared despite different library sizes.
#
# Run from the project root:  Rscript src/compare_gene_counts.r

# Design file: sample and group columns
DESIGN_FILE = "design.csv"

# Gene-level count matrix from salmon (src/combine_gene_counts.r)
SALMON_FILE = "results/gene_counts.csv"

# Directory with the featureCounts output of each sample (<sample>.txt)
GENOME_DIR = "../week11/counts"

# Output table with the group means of both methods
OUTPUT_FILE = "results/gene_comparison.csv"

# Genes to print: the ones identified visually in week11
GENES = c("SEC14L3", "RPL3", "DDX17", "UBE2L3", "SYNGR1", "PRAME")

# Minimum mean CPM (in either method) for a gene to enter the correlation
MIN_CPM = 10

# Counts per million of each column.
cpm <- function(m) t(t(m) / colSums(m) * 1e6)

# Load the design and the salmon gene counts.
cat("# Loading design from:", DESIGN_FILE, "\n")
design <- read.csv(DESIGN_FILE)
samples <- design$sample

cat("# Loading salmon gene counts from:", SALMON_FILE, "\n")
salmon <- read.csv(SALMON_FILE, check.names = FALSE)

# Load the featureCounts output of every sample (column 7 holds the count).
cat("# Loading featureCounts counts from:", GENOME_DIR, "\n")
genome <- sapply(samples, function(s) {
    fc <- read.delim(file.path(GENOME_DIR, paste0(s, ".txt")), comment.char = "#")
    setNames(fc[[7]], fc$Geneid)
})

# Keep the genes present in both.
genes <- intersect(salmon$gene, rownames(genome))
cat("# Genes in both matrices:", length(genes), "\n")
s_cpm <- cpm(as.matrix(salmon[match(genes, salmon$gene), samples]))
g_cpm <- cpm(genome[genes, samples])

# Group means for each method.
groups <- unique(design$group)
mean_by <- function(m, g) rowMeans(m[, design$sample[design$group == g], drop = FALSE])
out <- data.frame(gene = genes, name = salmon$name[match(genes, salmon$gene)])
for (g in groups) {
    out[[paste0("genome_", g)]] <- round(mean_by(g_cpm, g), 1)
    out[[paste0("salmon_", g)]] <- round(mean_by(s_cpm, g), 1)
}

# Fold change between the first two groups, by each method (+1 pseudocount).
a <- groups[1]
b <- groups[2]
out$genome_fold <- round((out[[paste0("genome_", a)]] + 1) / (out[[paste0("genome_", b)]] + 1), 2)
out$salmon_fold <- round((out[[paste0("salmon_", a)]] + 1) / (out[[paste0("salmon_", b)]] + 1), 2)

# Agreement between the methods over the expressed genes.
cat("# Correlation of log2 CPM between methods (genes with mean CPM >=", MIN_CPM, ")\n")
for (g in groups) {
    x <- out[[paste0("genome_", g)]]
    y <- out[[paste0("salmon_", g)]]
    keep <- pmax(x, y) >= MIN_CPM
    r <- cor(log2(x[keep] + 1), log2(y[keep] + 1))
    cat(sprintf("#   %s: r = %.3f over %d genes\n", g, r, sum(keep)))
}

# Print the genes of interest.
cat("# Genes identified in IGV (mean CPM per group)\n")
print(out[match(GENES, out$name), -1], row.names = FALSE)

# Save the table.
cat("# Saving comparison to:", OUTPUT_FILE, "\n")
write.csv(out, OUTPUT_FILE, row.names = FALSE, quote = FALSE)
