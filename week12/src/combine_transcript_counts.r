# Combine the salmon transcript-level quantifications of every sample in the
# design file into one transcript-level count matrix.
#
# One row per transcript, one column per sample. The values are the estimated
# read counts (salmon NumReads), not TPM. The gene id, gene name and transcript
# name of each transcript come from the GTF file.
#
# Run from the project root:  Rscript src/combine_transcript_counts.r

# Design file: one row per sample, the 'sample' column names the salmon output
DESIGN_FILE = "design.csv"

# Directory with one salmon output directory per sample (counts/<sample>/quant.sf)
COUNTS_DIR = "counts"

# GTF annotation with the transcript to gene mapping and the gene names
GTF_FILE = "gtf/chr22.gtf"

# Output transcript-level count matrix
OUTPUT_FILE = "results/transcript_counts.csv"

# Number of decimals to keep (salmon reports fractional counts)
DIGITS = 3

suppressPackageStartupMessages(library(tximport))

# Read the transcript table (transcript, gene, name, transcript_name) from a GTF file.
read_transcripts <- function(gtf_file) {
    cols <- c("seqname", "source", "feature", "start", "end", "score", "strand", "frame", "attributes")
    gtf <- read.delim(gtf_file, header = FALSE, comment.char = "#", col.names = cols,
                      colClasses = "character", quote = "")
    gtf <- gtf[gtf$feature == "transcript", ]
    attr <- function(key) sub(paste0('.*', key, ' "([^"]+)".*'), "\\1", gtf$attributes)
    data.frame(transcript = attr("transcript_id"), gene = attr("gene_id"),
               name = attr("gene_name"), transcript_name = attr("transcript_name"))
}

# Load the design file.
cat("# Loading design from:", DESIGN_FILE, "\n")
design <- read.csv(DESIGN_FILE)

# The salmon output file of every sample.
files <- file.path(COUNTS_DIR, design$sample, "quant.sf")
names(files) <- design$sample
missing <- files[!file.exists(files)]
if (length(missing) > 0) stop("missing salmon output: ", paste(missing, collapse = ", "))

# Import the transcript-level estimated counts.
cat("# Importing", length(files), "salmon quantifications from:", COUNTS_DIR, "\n")
txi <- tximport(files, type = "salmon", txOut = TRUE, countsFromAbundance = "no")
counts <- txi$counts

# Attach the gene id and names to each transcript.
cat("# Reading transcript annotations from:", GTF_FILE, "\n")
tx <- read_transcripts(GTF_FILE)
ann <- tx[match(rownames(counts), tx$transcript), c("gene", "name", "transcript_name")]
cat("# Transcripts without a GTF entry:", sum(is.na(ann$gene)), "\n")

# Build the matrix: transcript, gene, name, transcript_name, one column per sample.
matrix <- data.frame(transcript = rownames(counts), ann, round(counts, DIGITS),
                     check.names = FALSE, row.names = NULL)

# Save the matrix.
cat("# Saving", nrow(matrix), "transcripts x", ncol(counts), "samples to:", OUTPUT_FILE, "\n")
dir.create(dirname(OUTPUT_FILE), showWarnings = FALSE, recursive = TRUE)
write.csv(matrix, OUTPUT_FILE, row.names = FALSE, quote = FALSE)
