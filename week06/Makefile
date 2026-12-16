# Week 06 - Evaluate structural variants in five BAM files.
#
# No code is required for this assignment. This Makefile only downloads the
# data, prints the read signals I used to back up what I saw in IGV, and
# (optionally) drives a running IGV to save the snapshots in images/.

# Data location.
URL = https://data.biostarhandbook.com/courses/2026-appbio/igv

# Reference genome.
REF = fasta/ebola-1976.fa

# Chromosome name in the reference.
CHR = NC_002549.1

# Sample numbers.
SAMPLES = 1 2 3 4 5

# The BAM files.
BAMS = $(foreach s,$(SAMPLES),bam/sample_$(s).bam)

# Talk to IGV through its batch port.
NC = nc -w 120 localhost 60151

# Full path of this directory, needed by IGV.
DIR = $(shell pwd)

# Stop on errors and delete partial files.
SHELL := bash
.ONESHELL:
.SHELLFLAGS := -eu -o pipefail -c
.DELETE_ON_ERROR:
MAKEFLAGS += --warn-undefined-variables --no-print-directory

usage:
	@echo "#"
	@echo "# make data     download the reference and the five BAM files"
	@echo "# make stats    print the read signals for each sample"
	@echo "# make igv      save IGV snapshots to images/ (IGV must be running)"
	@echo "# make all      data + stats"
	@echo "# make clean    remove the downloaded data"
	@echo "#"

# Download the reference.
$(REF):
	mkdir -p $(dir $@)
	curl -s -o $@ $(URL)/fasta/ebola-1976.fa
	samtools faidx $@

# Download and index each BAM file.
bam/%.bam:
	mkdir -p $(dir $@)
	curl -s -o $@ $(URL)/bam/$*.bam
	samtools index $@

data: $(REF) $(BAMS)

# Signals per sample: mismatch rate, insert size, pair orientation,
# coverage in 500 bp windows, and soft-clip positions seen in at least 3 reads.
stats: data
	@for s in $(SAMPLES); do
		B=bam/sample_$$s.bam
		echo "# sample $$s"
		samtools stats $$B | grep ^SN | grep -E 'error rate|insert size|oriented|other orientation' | cut -f 2,3
		echo "coverage per 500 bp:"
		samtools depth -a $$B | awk '{w=int(($$2-1)/500); s[w]+=$$3; n[w]++} END{for(w=0;w<38;w++) printf "%d:%.0f ", w*500+1, s[w]/n[w]; print ""}'
		echo "soft-clip breakpoints:"
		samtools view -F 0x900 $$B | awk '$$6~/^[0-9]+S/{print $$4}' | sort -n | uniq -c | awk '$$1>=3{printf "%s(%s) ", $$2, $$1} END{print ""}'
		echo
	done

# Snapshot one sample: sample, region, file name, view (sv or small).
define SHOT
	echo "new" | $(NC)
	echo "genome $(DIR)/$(REF)" | $(NC)
	echo "snapshotDirectory $(DIR)/images" | $(NC)
	echo "maxPanelHeight 1500" | $(NC)
	echo "load $(DIR)/bam/sample_$(1).bam" | $(NC)
	echo "goto $(CHR):$(2)" | $(NC)
	if [ "$(4)" = sv ]; then
		echo "viewaspairs" | $(NC); echo "colorBy INSERT_SIZE" | $(NC)
		echo "group PAIR_ORIENTATION" | $(NC); echo "squish" | $(NC)
	else
		echo "colorBy READ_STRAND" | $(NC); echo "collapse" | $(NC)
	fi
	sleep 4
	echo "snapshot $(3)" | $(NC)
endef

igv: data
	mkdir -p images
	$(call SHOT,1,700-772,sample_1_snv.png,small)
	$(call SHOT,1,7925-7995,sample_1_deletion.png,small)
	$(call SHOT,2,7925-7995,sample_2_noise.png,small)
	$(call SHOT,2,1-18959,sample_2_overview.png,small)
	$(call SHOT,3,500-6500,sample_3_duplications.png,sv)
	$(call SHOT,4,4300-6700,sample_4_inversion.png,sv)
	$(call SHOT,5,4300-7700,sample_5_translocation.png,sv)

all: data stats

clean:
	rm -rf fasta bam

.PHONY: usage data stats igv all clean
