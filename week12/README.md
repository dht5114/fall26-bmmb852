# Week 12 - Generate a count matrix

I quantified the RNA-Seq tutorial samples against the transcriptome with
**salmon**, then wrote R scripts that combine the per-sample results into two
count matrices, both with gene names:

1. a **transcript-level** matrix: one row per transcript, as salmon reports it
2. a **gene-level** matrix: the sum of the transcript counts of each gene

A third script compares the gene-level matrix with last week's genome-based
counts (HISAT2 + featureCounts). It checks whether the matrices support what I
found by eye in IGV.

| | |
|---|---|
| Data | RNA-Seq tutorial data: 3 HBR (brain) and 3 UHR (cancer cell line mix) samples, single-end 100 bp, chr22 only |
| Transcriptome | `fasta/chr22.transcripts.fa` (4,506 transcripts) with `gtf/chr22.gtf` |
| Quantification | `salmon quant --libType A` (course `rnaseq.salmon.2026.mk`) |
| Scripts | [src/combine_transcript_counts.r](src/combine_transcript_counts.r), [src/combine_gene_counts.r](src/combine_gene_counts.r), [src/compare_gene_counts.r](src/compare_gene_counts.r) |
| Outputs | `results/transcript_counts.csv` (4,501 × 6), `results/gene_counts.csv` (1,369 × 6), `results/gene_comparison.csv` |

## How to run

Two environments are needed: `bioinfo` for salmon, and an R environment with the
Bioconductor package `tximport`. I created the R environment this week:

```bash
micromamba install -n bioinfo -c bioconda -c conda-forge salmon
micromamba create -n stats -c conda-forge -c bioconda r-base bioconductor-tximport
```

Quantify all samples (from `bioinfo`):

```bash
micromamba activate bioinfo
make data      # download and unpack the tutorial data (includes design.csv)
make batch     # salmon index once, then salmon quant for each sample in parallel
```

Build the count matrices (from `stats`):

```bash
micromamba activate stats
make matrix    # results/transcript_counts.csv and results/gene_counts.csv
make compare   # results/gene_comparison.csv (needs ../week11/counts from last week)
```

The scripts can also be run directly from the project root, or from RStudio
with the working directory set to `week12/`:

```bash
Rscript src/combine_transcript_counts.r
Rscript src/combine_gene_counts.r
Rscript src/compare_gene_counts.r
```

Every script lists its inputs, outputs and parameters in capital letters at the
top, and prints a `#` line before each step:

```
# Loading design from: design.csv
# Importing 6 salmon quantifications from: counts
# Reading transcript annotations from: gtf/chr22.gtf
# Transcripts without a GTF entry: 0
# Saving 4501 transcripts x 6 samples to: results/transcript_counts.csv
```

## The quantification

Salmon mapped 29–35% of the reads to the transcriptome. HISAT2 aligned 47–53% to
the genome last week. The difference makes sense, because reads from introns and
unannotated regions can't match any transcript. Salmon also inferred the library
type as **SR** (reverse-stranded single-end) in every sample, with 93–95% of
mapped reads on the reverse strand. This agrees with the `-s 2` setting used for
featureCounts last week.

## The count matrices

**Transcript level**: the gene id, gene name and transcript name come from the
GTF:

```
transcript,gene,name,transcript_name,HBR_1,HBR_2,HBR_3,UHR_1,UHR_2,UHR_3
ENST00000328933.9,ENSG00000100321.14,SYNGR1,SYNGR1-001,724.413,951.819,816.372,29.313,25.298,23.045
```

**Gene level**: `transcripts` is the number of annotated transcripts of the gene:

```
gene,name,transcripts,HBR_1,HBR_2,HBR_3,UHR_1,UHR_2,UHR_3
ENSG00000008735.13,MAPK8IP2,2,402,543.815,474,14,17.34,8.981
```

The values are salmon's **estimated read counts** (`NumReads`), not TPM. They can
be fractional because salmon splits a read that fits several transcripts between
them.

Checks I ran:

- **Spot check against the raw files.** The SYNGR1-001 row above matches
  `NumReads` in each `counts/<sample>/quant.sf`.
- **Gene = sum of transcripts.** For all 1,369 genes, the gene-level count equals
  the sum of that gene's transcript counts in the transcript matrix, with no
  mismatches.
- **Nothing lost.** Column totals in both matrices equal the number of reads
  salmon mapped (for example, 40,779 for HBR_1).
- **Annotation complete.** Every quantified transcript has a GTF entry. There are
  4,501 rather than 4,506 because salmon drops 5 transcripts whose sequence
  duplicates another one.

## Does the count matrix support what I saw in IGV last week?

`make compare` converts both the salmon gene counts and the featureCounts counts
to CPM (over the reads each method assigned) and averages them per group:

| Gene (week11 finding) | Genome HBR | Salmon HBR | Genome UHR | Salmon UHR | Fold HBR/UHR genome | Fold HBR/UHR salmon |
|---|---:|---:|---:|---:|---:|---:|
| SEC14L3: not expressed | 0 | 0 | 0 | 0 | – | – |
| RPL3: strong in all | 16,379 | 15,713 | 56,992 | 52,337 | 0.29 | 0.30 |
| DDX17: replicates agree | 38,071 | 36,306 | 41,545 | 37,834 | 0.92 | 0.96 |
| SYNGR1: higher in brain | 20,047 | 19,190 | 894 | 788 | 22.4 | 24.3 |
| PRAME: UHR only | 0 | 0 | 11,290 | 10,321 | 0 | 0 |

**Yes, at the gene level the matrix supports every visual finding.**
- *SEC14L3* has no reads at all.
- *RPL3* is among the most highly expressed genes, about 3× higher in UHR.
- *SYNGR1* is about 24× higher in brain, the same fold change I estimated last
  week (the genome-based value here is 22.4 because this script divides by
  assigned rather than mapped reads).

Across all expressed genes (mean CPM ≥ 10), the two methods correlate at
r = 0.86 (HBR) and 0.88 (UHR) on a log scale.

### Where the two methods disagree

The genes that differ most are informative:

| Gene | Genome HBR | Salmon HBR | Genome UHR | Salmon UHR | Why |
|---|---:|---:|---:|---:|---|
| IGLC2 | 0 | 8 | 15,018 | 44,570 | Probably sequence similarity: IGLC2 and IGLC3 are near copies, so genome alignments become multi-mapped and dropped, while salmon splits the reads (not checked further) |
| MIF | 387 | 2,812 | 981 | 7,860 | MIF sits inside the read-through gene `AP000350.10` on the same strand |
| PDXP | 74 | 5,347 | 19 | 1,692 | PDXP sits inside `SH3BP1` on the same strand |

For *MIF*, I checked last week's BAM: all 117 reads over the gene in HBR_1 are
unique alignments (`NH:i:1`), so this is not multi-mapping. featureCounts throws
the reads away as **ambiguous** because they overlap two genes on the same
strand. Salmon instead assigns them to the transcript they fit best. When one gene
lies inside another, the gene-level genome counts can be far too low.

### Transcript-level counts need more care

The transcript matrix agrees with last week's result for *SYNGR1*: almost all of
the gene's reads go to **SYNGR1-001**, the only isoform with the long last exon
that I saw covered in IGV.

*UBE2L3*, the gene I used for isoforms, shows the problem:

| Transcript | HBR_1 | HBR_2 | HBR_3 | UHR_1 | UHR_2 | UHR_3 |
|---|---:|---:|---:|---:|---:|---:|
| UBE2L3-001 | **0** | 238 | 191 | 468 | 298 | 326 |
| UBE2L3-201 | **206** | 0 | 0 | 0 | 0 | 0 |
| UBE2L3-002 | 0 | 0 | 5 | 0 | 4 | 12 |

In HBR_1, salmon gave all the reads to **UBE2L3-201**, and in the other five
samples to **UBE2L3-001**. These two transcripts differ only in their first exon,
and last week I found that neither first exon has meaningful coverage (0–0.4×). So
the reads cannot tell them apart, and the split between them is effectively
arbitrary. Last week's splice junctions (11 reads into the 001 first exon, 0 into
the 201 one) favor 001.

*RPL3* shows a milder version. Its reads are split between RPL3-001 and RPL3-003,
and which one gets more changes from sample to sample: 405 vs 236 in HBR_1, but
244 vs 479 in HBR_2. The gene-level sums are stable, but individual transcript
counts are not always.

## Experience with AI prompting

Since week 9 I have done these assignments with Claude Code, an AI coding agent
that works directly in my repository. I kept one long conversation going from
the Create a workflow assignment (week 9) to this one, so the AI remembered
earlier weeks: last week's IGV findings were already part of the conversation
when I asked whether the count matrices supported them. Moreover, my other 
coding projects with Claude Code allows the AI to remember my expectation and
personal requirement when generating scripts.

**How I prompted.** My prompts were short. Each week I pasted screenshots of the
course material, so the AI understands my expectation. For example, the "Coding 
with the AI" page is why every script here has capitalized parameters at the top 
and `#` progress messages. I didn't have to spell out that style separately.

**What worked well**
- **It used the files that were already there.** It looked at `design.csv`, the
  GTF and the salmon output before writing code. It took gene names from the GTF
  rather than biomaRt, the same approach the course page ends up with.
- **It reused my earlier work.** Week 9's Makefile came from week 8's. Week 10
  kept week 9's design-file + `parallel` structure and swapped variant calling
  for peak calling. This week's comparison reads week 11's featureCounts
  results directly.
- **It found its own problems.** In week 9, it saw that `bcftools merge` was
  marking well-supported sites as `LowQual` and found the `-F x` option. In week
  10, it noticed that `bwa mem` would discard the 25 bp reads and switched to
  `bowtie2`. This week, it noticed that the transcript counts for UBE2L3 flipped
  between isoforms from one sample to the next.

**What I had to watch**
- **It changes things on my computer.** It installed tools into my `bioinfo`
  environment (macs3, deeptools, salmon) and created a new `stats` environment
  for R. It also loaded files into my open IGV to take screenshots, which
  replaced whatever session I had open. It told me each time, but these are real
  changes to my setup, not just files in the repository.
- **It doesn't always know what I want from data.** RSV has no ChIP-seq data, so
  in week 10 it picked a new organism and BioProject (yeast Sfp1) without
  asking. That was a reasonable choice, but it was mine to make, and I had to
  read the README to understand why.
- **Running code is not the same as correct code.** The scripts here ran on the
  first try. What convinced me they were right were the checks: rows matching
  `quant.sf`, gene counts equal to the sum of their transcripts, and column
  totals equal to mapped reads. I asked to see the numbers, not just
  "it works."
- **I kept git in my own hands.** From week 9 on, I asked it not to commit, only
  to tell me the commands. It also warned me to `git add` only specific files,
  because the data folders are many gigabytes and have no `.gitignore`.

**What I took away.** The AI is fast at the parts that used to take me the
longest: finding a suitable BioProject, writing Makefile rules, and parsing a
GTF. That leaves my time for deciding whether the result makes sense. The most
interesting findings came from questioning the output, not from the code
running. Examples are the overlapping-gene problem in featureCounts and the
UBE2L3 isoform swap.

## Challenges

- **Missing tools.** Neither `salmon` nor `tximport` was installed. Adding
  tximport to the system R would have changed my global R library, so I made a
  separate `stats` environment. The cost is switching environments between
  `make batch` and `make matrix`, so the `RSCRIPT` variable in the Makefile lets
  you point at any R that has tximport.
- **Fractional counts.** Salmon reports fractional `NumReads`. I kept three
  decimals rather than rounding to integers, so the gene sums stay exact. Tools
  such as DESeq2 can round later.
- **Different denominators.** CPM over assigned reads vs over mapped reads gives
  slightly different fold changes (22.4× vs 24×) for the same featureCounts data.
  This made me check which denominator each number used.
- **Course Makefile.** The help target referred to an undefined `${COUNT}`
  variable. I fixed it, and added the `matrix` and `compare` targets.
