# Week 15 - Functional enrichment
#
# Downloads a design and a count matrix (human airway cells, dexamethasone vs
# control, 4 donors), finds the differentially expressed (DE) genes, tests which
# Gene Ontology (GO) terms they are enriched in, and plots the results.
#
# Usage:
#   make all          # everything below, in this order
#   make data         # download the design and the counts
#   make de           # DE genes with edgeR, donors paired
#   make enrich       # GO enrichment: ORA and GSEA
#   make plots        # the plots
#   make course       # the course scripts (unpaired edgeR, ORA) for comparison
#   make checks       # how far can the results be trusted?
#   make clean        # remove the data, results and plots
#
# Requirements: R with edgeR, clusterProfiler, org.Hs.eg.db, ggplot2, patchwork
#               and optparse (the 'stats' environment), curl

# Where the data comes from
DESIGN_URL = https://data.biostarhandbook.com/data/design.airway.2026.csv
COUNTS_URL = https://data.biostarhandbook.com/data/gene_counts.airway.2026.csv

# Input files
DESIGN = csv/design.csv
COUNTS = csv/gene_counts.csv

# Design column that pairs the samples
BLOCK = celltype

# DE tables: my paired model, and the course script
DE = csv/edger_paired.csv
DE_COURSE = csv/edger_course.csv

# Enrichment results
ORA = results/ora.csv
GSEA = results/gsea.csv
GSEA_RDS = csv/gsea.rds
CHECKS = results/checks.csv

# ORA of the course script
ORA_COURSE = csv/course_ora_terms.csv
ORA_COURSE_Z = csv/course_ora_scores.csv

# Genes used for ORA: FDR below, and absolute log2 fold change at least
FDR = 0.05
LFC = 1

# GO ontology: BP, MF or CC ('make checks' is written for BP)
ONT = BP

# Plots: directory, format (png or pdf), terms per direction
PLOTS = plots
EXT = png
TOP = 10

# Terms of the running score plot: response to glucocorticoid (the positive
# control), cellular response to hormone stimulus, sensory organ development
TERMS = GO:0051384,GO:0032870,GO:0007423

# The Rscript command (needs the packages listed above)
RSCRIPT = Rscript

# --- All definitions above this line. All code below this line ---

# Delete a file when the command that makes it fails.
.DELETE_ON_ERROR:

# Show the usage.
usage:
	@sed -n '/^# Usage/,/^# Requirements/p' Makefile | sed '$$d'

# Download the design and the counts.
data: $(DESIGN) $(COUNTS)

$(DESIGN):
	mkdir -p $(dir $@)
	curl -fsSL $(DESIGN_URL) > $@

$(COUNTS):
	mkdir -p $(dir $@)
	curl -fsSL $(COUNTS_URL) > $@

# Differential expression within donors.
de: $(DE)

$(DE): $(DESIGN) $(COUNTS) src/edger_paired.r
	$(RSCRIPT) src/edger_paired.r -d $(DESIGN) -c $(COUNTS) -b $(BLOCK) -f $(FDR) -o $@

# GO enrichment.
enrich: $(ORA)

$(ORA): $(DE) src/enrichment.r
	$(RSCRIPT) src/enrichment.r -c $(DE) -f $(FDR) -l $(LFC) -t $(ONT) -o $(ORA) -g $(GSEA) -r $(GSEA_RDS)

# The plots.
plots: $(ORA)
	$(RSCRIPT) src/plot_enrichment.r -d $(DESIGN) -c $(DE) -b $(BLOCK) -o $(ORA) -g $(GSEA) -r $(GSEA_RDS) \
	    -n $(TOP) -t $(TERMS) -p $(PLOTS) -x $(EXT)

# The course scripts, for comparison.
$(DE_COURSE): $(DESIGN) $(COUNTS) src/edger.r
	$(RSCRIPT) src/edger.r -d $(DESIGN) -c $(COUNTS) -o $@

course: $(DE_COURSE)
	$(RSCRIPT) src/profiler.r -d $(DESIGN) -c $(DE_COURSE) -o $(ORA_COURSE) -z $(ORA_COURSE_Z)

# How far can the results be trusted?
checks: $(ORA) $(DE_COURSE)
	$(RSCRIPT) src/checks.r -c $(DE) -u $(DE_COURSE) -f $(FDR) -l $(LFC) -o $(CHECKS)

# Everything.
all: data de enrich plots course checks

# Remove the data, results and plots.
clean:
	rm -rf csv results $(PLOTS)

.PHONY: usage data de enrich plots course checks all clean
