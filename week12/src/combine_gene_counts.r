# Combine the salmon transcript-level quantifications of every sample in the
# design file into one gene-level count matrix.
#
# The count of a gene is the sum of the estimated counts of all its transcripts
# (tximport with a transcript to gene table). One row per gene, one column per
# sample, plus the gene name and the number of transcripts in the gene.
#
# Run from the project root:  Rscript src/combine_gene_counts.r

# Design file: one row per sample, the 'sample' column names the salmon output
DESIGN_FILE = "design.csv"

# Directory with one salmon output directory per sample (counts/<sample>/quant.sf)
COUNTS_DIR = "counts"

# GTF annotation with the transcript to gene mapping and the gene names
GTF_FILE = "gtf/chr22.gtf"

# Output gene-level count matrix
OUTPUT_FILE = "results/gene_counts.csv"

# Number of decimals to keep (salmon reports fractional counts)
DIGITS = 3

suppressPackageStartupMessages(library(tximport))

# Read the transcript table (transcript, gene, name) from a GTF file.
read_transcripts <- function(gtf_file) {
    cols <- c("seqname", "source", "feature", "start", "end", "score", "strand", "frame", "attributes")
    gtf <- read.delim(gtf_file, header = FALSE, comment.char = "#", col.names = cols,
                      colClasses = "character", quote = "")
    gtf <- gtf[gtf$feature == "transcript", ]
    attr <- function(key) sub(paste0('.*', key, ' "([^"]+)".*'), "\\1", gtf$attributes)
    data.frame(transcript = attr("transcript_id"), gene = attr("gene_id"), name = attr("gene_name"))
}

# Load the design file.
cat("# Loading design from:", DESIGN_FILE, "\n")
design <- read.csv(DESIGN_FILE)

# The salmon output file of every sample.
files <- file.path(COUNTS_DIR, design$sample, "quant.sf")
names(files) <- design$sample
missing <- files[!file.exists(files)]
if (length(missing) > 0) stop("missing salmon output: ", paste(missing, collapse = ", "))

# The transcript to gene table.
cat("# Reading transcript to gene mapping from:", GTF_FILE, "\n")
tx <- read_transcripts(GTF_FILE)

# Import the counts and sum them over the transcripts of each gene.
cat("# Importing", length(files), "salmon quantifications from:", COUNTS_DIR, "\n")
txi <- tximport(files, type = "salmon", tx2gene = tx[, c("transcript", "gene")],
                countsFromAbundance = "no")
counts <- txi$counts

# Gene name and number of annotated transcripts of each gene.
genes <- rownames(counts)
name <- tx$name[match(genes, tx$gene)]
n_tx <- as.vector(table(tx$gene)[genes])

# Build the matrix: gene, name, transcripts, one column per sample.
matrix <- data.frame(gene = genes, name = name, transcripts = n_tx, round(counts, DIGITS),
                     check.names = FALSE, row.names = NULL)

# Save the matrix.
cat("# Saving", nrow(matrix), "genes x", ncol(counts), "samples to:", OUTPUT_FILE, "\n")
dir.create(dirname(OUTPUT_FILE), showWarnings = FALSE, recursive = TRUE)
write.csv(matrix, OUTPUT_FILE, row.names = FALSE, quote = FALSE)
