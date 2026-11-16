# RNA-Seq Analysis with the Salmon aligner

# The location for the data
DATA_URL=http://data.biostarhandbook.com/data/rnaseq-tutorial-2026.tar.gz

# The reference genome file
FASTA=fasta/chr22.transcripts.fa

# The directory for the index
FASTA_IDX_DIR = fasta/chr22.salmon

# The index file sentinel
FASTA_IDX = ${FASTA_IDX_DIR}/index.ctab

# The annotation file
GTF=gtf/chr22.gtf

# The sample name
SAMPLE = HBR_1

# The path to the read file
R1=fastq/${SAMPLE}_R1.fq

# Countdir files as text
COUNT_DIR = counts/${SAMPLE}

# Salmon counts file
COUNTS = ${COUNT_DIR}/quant.sf

# Design file
DESIGN = design.csv


# The design file
DESIGN = design.csv

# Run two jobs at a time since the alignment is already multithreadedwith 4 threads, thus using 2x4=8 cores
PARALLEL = parallel --eta --colsep , --header : --jobs 2 --lb

# The Rscript command (needs the tximport package, e.g. the 'stats' environment)
RSCRIPT = Rscript

# Count matrices built from the salmon output
TX_MATRIX = results/transcript_counts.csv
GENE_MATRIX = results/gene_counts.csv

# Comparison with the genome-based counts of week11
COMPARISON = results/gene_comparison.csv

# --- All definitions above this line. All code below this line ---

# First target is the help.
help:
	@echo "# "
	@echo "# SAMPLE=${SAMPLE}"
	@echo "# FASTA=${FASTA}"
	@echo "# R1=${R1}"
	@echo "# COUNTS=${COUNTS}"
	@echo "# "
	@echo "# make data"
	@echo "# make index"
	@echo "# make counts"
	@echo "# "
	@echo "# make all"
	@echo "# make batch"
	@echo "# "
	@echo "# make matrix      # transcript and gene count matrices (R, tximport)"
	@echo "# make compare     # compare with the week11 genome-based counts"
	@echo "# "


# Download and unpack the data
${FASTA} ${GTF} ${R1} &:
	curl ${DATA_URL} | tar xzvf -

data: ${FASTA} ${GTF} ${R1}
	ls -lh ${FASTA} ${GTF} ${R1}

# The index file
${FASTA_IDX}: ${FASTA}
	salmon index --transcripts ${FASTA} --index ${FASTA_IDX_DIR}

# Index the genome.
index: ${FASTA_IDX}
	ls -lh ${FASTA_IDX}

${COUNTS}: ${FASTA_IDX} ${R1}
	mkdir -p $(dir ${COUNT_DIR})
	salmon quant --index ${FASTA_IDX_DIR} --libType A -r ${R1} --output ${COUNT_DIR}

counts: ${COUNTS}
	ls -lh ${COUNTS}

all: counts

# Generate all counts for every sample
batch:
	# Ensure that the index is built before running the alignments.
	make index
	
	# Run the quantifications for each sample.
	cat $(DESIGN) | $(PARALLEL) make SAMPLE={sample} all

# Transcript-level count matrix with gene names.
${TX_MATRIX}: ${DESIGN} ${GTF} src/combine_transcript_counts.r
	${RSCRIPT} src/combine_transcript_counts.r

# Gene-level count matrix: the sum of the transcript counts of each gene.
${GENE_MATRIX}: ${DESIGN} ${GTF} src/combine_gene_counts.r
	${RSCRIPT} src/combine_gene_counts.r

# Both count matrices.
matrix: ${TX_MATRIX} ${GENE_MATRIX}

# Compare the gene counts with the genome-based counts (needs ../week11/counts).
compare: ${GENE_MATRIX}
	${RSCRIPT} src/compare_gene_counts.r


.PHONY: all help download index align bam bw counts matrix compare

# Additional Makefile settings
SHELL := bash
.DELETE_ON_ERROR:
.ONESHELL:
.SHELLFLAGS := -eu -o pipefail -c
MAKEFLAGS += --warn-undefined-variables --no-print-directory
