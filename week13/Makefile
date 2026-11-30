# Week 13 - Evaluate simulations
#
# Simulates an RNA-Seq count matrix with a known answer (PROPER), runs edgeR
# and DESeq2 on it, and scores each method against the truth (TP, FP, TN, FN,
# precision, recall, F1, MCC). Every simulation runs in its own directory,
# runs/seed_<SEED>/, so that several seeds can be compared.
#
# Usage:
#   make all              # simulate, edgeR, DESeq2 and evaluate for SEED
#   make all SEED=7       # the same with another seed
#   make seeds            # every seed in SEEDS, then the combined summary
#   make summary          # combine the summaries of all runs
#   make clean            # remove all runs and results
#
# Requirements: R with PROPER, edgeR, DESeq2 and optparse (the 'stats' environment),
#               GNU parallel for 'make seeds'

# Random seed of the simulation (the course example uses 84)
SEED = 84

# Seeds used by 'make seeds'
SEEDS = 1 2 3 4 5 6 7 8 9 10 84

# Simulation parameters (see Rscript src/simulate_counts.r -h)
N_GENES = 10000
N_REPS = 3
DISPERSION = low
LIBRARY_SIZE = 1

# FDR cutoff used to call a gene significant
FDR = 0.05

# The directory of one run
DIR = runs/seed_$(SEED)

# Files of one run
DESIGN = $(DIR)/simulated_design.csv
COUNTS = $(DIR)/simulated_counts.csv
EDGER = $(DIR)/edger.csv
DESEQ2 = $(DIR)/deseq2.csv
EVAL_EDGER = $(DIR)/edger.eval.csv
EVAL_DESEQ2 = $(DIR)/deseq2.eval.csv
RUN_SUMMARY = $(DIR)/summary.csv

# Combined summary of all runs, and its averages per method
SUMMARY = results/summary.csv
AVERAGES = results/summary_by_method.csv

# The Rscript command (needs the packages listed above)
RSCRIPT = Rscript

# Number of seeds simulated at the same time
JOBS = 4

# --- All definitions above this line. All code below this line ---

# Show the usage.
usage:
	@sed -n '/^# Usage/,/^# Requirements/p' Makefile | sed '$$d'

# Simulate the counts.
simulate: $(COUNTS)

$(COUNTS):
	mkdir -p $(DIR)
	$(RSCRIPT) src/simulate_counts.r -s $(SEED) -n $(N_GENES) -r $(N_REPS) \
	    -e $(DISPERSION) -l $(LIBRARY_SIZE) -d $(DESIGN) -o $(COUNTS)

# Differential expression with edgeR and DESeq2.
edger: $(EDGER)

$(EDGER): $(COUNTS)
	$(RSCRIPT) src/edger.r -c $(COUNTS) -d $(DESIGN) -o $@

deseq2: $(DESEQ2)

$(DESEQ2): $(COUNTS)
	$(RSCRIPT) src/deseq2.r -c $(COUNTS) -d $(DESIGN) -o $@

# Score both methods against the simulation.
evaluate: $(RUN_SUMMARY)

$(RUN_SUMMARY): $(EDGER) $(DESEQ2)
	rm -f $@
	$(RSCRIPT) src/evaluate.r -c $(COUNTS) -r $(EDGER) -o $(EVAL_EDGER) -s $@ -f $(FDR) -m edgeR -e $(SEED)
	$(RSCRIPT) src/evaluate.r -c $(COUNTS) -r $(DESEQ2) -o $(EVAL_DESEQ2) -s $@ -f $(FDR) -m DESeq2 -e $(SEED)

# One complete run.
all: simulate edger deseq2 evaluate

# Run every seed, then combine the summaries.
seeds:
	parallel -j $(JOBS) --lb $(MAKE) all SEED={} ::: $(SEEDS)
	$(MAKE) summary

# Combine the summaries of all runs and average them per method.
summary:
	$(RSCRIPT) src/summarize_runs.r -i runs -o $(SUMMARY) -a $(AVERAGES)

# Remove all runs and results.
clean:
	rm -rf runs results

.PHONY: usage simulate edger deseq2 evaluate all seeds summary clean
