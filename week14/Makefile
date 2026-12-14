# Week 14 - Generate plots
#
# Downloads a design and a count matrix (MRSA, sodium propionate vs no treatment),
# finds the differentially expressed (DE) genes with edgeR, and draws PCA plots and
# heatmaps with my scripts. The course scripts run on the same data for comparison.
#
# Usage:
#   make all          # everything below, in this order
#   make data         # download the design and the counts
#   make de           # DE genes with edgeR
#   make pca          # my PCA plots: all, DE and non-DE genes
#   make heatmap      # my heatmaps: DE genes, and the most variable genes
#   make course       # the same plots with the course scripts
#   make robustness   # correlations, leave one out, wrong groups
#   make clean        # remove the data, plots and results
#
# Requirements: R with DESeq2, edgeR, ComplexHeatmap, ggplot2, ggrepel, patchwork
#               and optparse (the 'stats' environment), curl

# Where the data comes from
DESIGN_URL = https://data.biostarhandbook.com/data/design.mrsa.2026.csv
COUNTS_URL = https://data.biostarhandbook.com/data/gene_counts.mrsa.2026.csv

# Input files
DESIGN = csv/design.csv
COUNTS = csv/gene_counts.csv

# edgeR results
EDGER = csv/edger.csv

# Output directories
PLOTS = plots
RESULTS = results

# FDR cutoff of the DE genes
FDR = 0.05

# Smallest absolute log2 fold change of a gene on the DE heatmap
LFC = 1

# Number of genes on the heatmap of the most variable genes
TOP = 500

# Plot format: png or pdf
EXT = png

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

# Differential expression with edgeR.
de: $(EDGER)

$(EDGER): $(DESIGN) $(COUNTS) src/edger.r
	$(RSCRIPT) src/edger.r -d $(DESIGN) -c $(COUNTS) -o $@

# My PCA plots.
pca: $(EDGER)
	$(RSCRIPT) src/plot_pca.r -d $(DESIGN) -c $(COUNTS) -g all -s $(RESULTS)/pca_scores.csv -o $(PLOTS)/pca_all.$(EXT)
	$(RSCRIPT) src/plot_pca.r -d $(DESIGN) -c $(COUNTS) -r $(EDGER) -f $(FDR) -g de -o $(PLOTS)/pca_de.$(EXT)
	$(RSCRIPT) src/plot_pca.r -d $(DESIGN) -c $(COUNTS) -r $(EDGER) -f $(FDR) -g nonde -o $(PLOTS)/pca_nonde.$(EXT)

# My heatmaps.
heatmap: $(EDGER)
	$(RSCRIPT) src/plot_heatmap.r -d $(DESIGN) -c $(COUNTS) -r $(EDGER) -f $(FDR) -l $(LFC) -g de -o $(PLOTS)/heatmap_de.$(EXT)
	$(RSCRIPT) src/plot_heatmap.r -d $(DESIGN) -c $(COUNTS) -t $(TOP) -g variable -o $(PLOTS)/heatmap_variable.$(EXT)

# The same plots with the course scripts.
course: $(EDGER)
	$(RSCRIPT) src/pca.r -d $(DESIGN) -c $(COUNTS) -o $(PLOTS)/course_pca.$(EXT)
	$(RSCRIPT) src/pca.r -d $(DESIGN) -c $(EDGER) -f $(FDR) -o $(PLOTS)/course_pca_de.$(EXT)
	$(RSCRIPT) src/pca.r -d $(DESIGN) -c $(EDGER) -f $(FDR) --invert -o $(PLOTS)/course_pca_nonde.$(EXT)
	$(RSCRIPT) src/heatmap.r -d $(DESIGN) -c $(EDGER) -f $(FDR) -o $(PLOTS)/course_heatmap.$(EXT)

# How robust is the experiment?
robustness: $(DESIGN) $(COUNTS)
	$(RSCRIPT) src/robustness.r -d $(DESIGN) -c $(COUNTS) -f $(FDR) -o $(RESULTS)/robustness.csv

# Everything.
all: data de pca heatmap course robustness

# Remove the data, plots and results.
clean:
	rm -rf csv $(PLOTS) $(RESULTS)

.PHONY: usage data de pca heatmap course robustness all clean
