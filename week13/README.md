# Week 13 - Evaluate simulations

I simulated RNA-Seq counts where the answer is known, ran **edgeR** and
**DESeq2** on them, and wrote code that compares each method's calls with the
truth. Then I repeated the whole process with 11 different random seeds.

| | |
|---|---|
| Simulation | [src/simulate_counts.r](src/simulate_counts.r) (course script, PROPER): 10,000 genes, 3 vs 3 replicates, low dispersion, 1 million reads per sample |
| DE methods | [src/edger.r](src/edger.r) (quasi-likelihood F-test) and [src/deseq2.r](src/deseq2.r), course scripts, unchanged |
| My scripts | [src/evaluate.r](src/evaluate.r) (TP/FP/TN/FN and scores), [src/summarize_runs.r](src/summarize_runs.r) (combines seeds) |
| Cutoff | FDR < 0.05 |
| Outputs | `runs/seed_<N>/` (counts, edger.csv, deseq2.csv, per-gene classification), `results/summary.csv`, `results/summary_by_method.csv` |

## How to run

The R packages go in the `stats` environment from last week:

```bash
micromamba install -n stats -c conda-forge -c bioconda bioconductor-edger bioconductor-deseq2 bioconductor-proper r-optparse
micromamba activate stats
```

Then:

```bash
make all              # seed 84: simulate -> edgeR -> DESeq2 -> evaluate, in runs/seed_84/
make all SEED=7       # another seed
make seeds            # seeds 1-10 and 84 in parallel, then results/summary.csv
```

Each script can also be run directly. For example, to evaluate a DE result:

```bash
Rscript src/evaluate.r -c runs/seed_84/simulated_counts.csv -r runs/seed_84/edger.csv -o edger.eval.csv
```

All 11 seeds take about 25 seconds.

## How the evaluation works

`src/evaluate.r` matches every simulated gene to the DE result and classifies it:

| | FDR < 0.05 | FDR ≥ 0.05 or not tested |
|---|---|---|
| **changed** | TP | FN |
| **unchanged** | FP | TN |

One detail matters here. **The DE output files contain only the genes the method
actually tested.** For seed 84, that is 2,201 genes for edgeR and 2,804 for
DESeq2, out of 10,000. A gene the method filtered out was not called
significant, so I count it as negative. A changed gene that was filtered out is
therefore a false negative. The script also reports scores over the tested genes
only. I checked its counts with a separate one-line `awk` command and got the
same numbers.

## Scoring formulas

The four counts become single numbers in several ways:

- **Precision** = TP / (TP + FP): of the genes called significant, the fraction
  that really changed. 1 − precision is the **observed false discovery rate**,
  which should be about 5% if FDR < 0.05 works as intended.
- **Recall** (sensitivity) = TP / (TP + FN): the fraction of changed genes
  that were found.
- **F1** = 2·TP / (2·TP + FP + FN): combines precision and recall and ignores TN.
- **MCC** (Matthews correlation coefficient) =
  (TP·TN − FP·FN) / √((TP+FP)(TP+FN)(TN+FP)(TN+FN)). This ranges from −1 to 1, and
  0 means no better than guessing.

**I use MCC as the single score.** With about 1.7% of genes changed, accuracy
((TP+TN)/all) is useless: calling nothing significant still scores 98.4%. MCC
uses all four counts and stays informative when one class is rare.

## How many TP, FP, TN and FN? (seed 84)

| Method | Tested | TP | FP | TN | FN | Precision | Recall | F1 | MCC |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| edgeR | 2,201 | 46 | 4 | 9,833 | 117 | 0.92 | 0.28 | 0.43 | 0.506 |
| DESeq2 | 2,804 | 57 | 18 | 9,819 | 106 | 0.76 | 0.35 | 0.48 | 0.511 |

The simulation changed 163 genes, and both methods found only about a third of
them. The false negatives come from three sources:

| Why a changed gene was missed | edgeR | DESeq2 |
|---|---:|---:|
| Too few reads, failed the simulation's own coverage filter (`fail`) | 31 | 31 |
| Passed that filter, but the method's own filter removed it | 32 | 0 |
| Tested, but FDR ≥ 0.05 | 54 | 75 |

## Looking at FP and FN genes

Raw counts (A1 A2 A3 | B1 B2 B3), the fold change, and the FDR from each method:

| Gene | Truth | Counts A | Counts B | edgeR FDR | DESeq2 FDR | Call |
|---|---|---|---|---:|---:|---|
| GENE-7570 | unchanged | 302 326 372 | 821 944 712 | 0.008 | 3×10⁻⁷ | FP in both |
| GENE-8549 | unchanged | 68 143 73 | 11 18 22 | 0.026 | 2×10⁻⁶ | FP in both |
| GENE-3184 | unchanged | 0 0 0 | 1 8 16 | not tested | 0.032 | FP in DESeq2 |
| GENE-9933 | changed | 0 0 0 | 5 2 8 | not tested | 0.10 | FN in both |
| GENE-633 | changed | 4 2 5 | 0 1 1 | not tested | 1.00 | FN in both |
| GENE-61 | changed | 4661 3574 4722 | 395 363 355 | 2×10⁻⁴ | 1×10⁻⁶¹ | TP in both, for comparison |

- **GENE-7570 and GENE-8549 are false positives that no method could avoid.** The
  counts really do differ by about 2.5× and 5.6×, consistently across all three
  replicates. The simulation labels them unchanged, but the random draw produced a
  difference anyway. Any method that looks only at the counts would call these.
  With thousands of genes tested, a few such coincidences are what FDR < 0.05
  allows for.
- **GENE-3184 is a low-count call.** 0 vs 1–16 reads gives a fold change of 45×,
  but the counts are too small to be convincing: one replicate with 1 read and
  another with 16 is huge variation. edgeR's `filterByExpr()` removed this gene
  before testing. DESeq2 keeps any gene with at least 10 reads in total, tested
  it and called it. Only 2 of DESeq2's 18 false positives look like this,
  with 25 and 33 reads in total. The other 16 have 81 to about 4,800 reads.
  Those come from DESeq2's much smaller p-values overall. For 11 of them, the same
  counts give edgeR an FDR between 0.11 and 0.43, while DESeq2 gives below 0.05.
- **GENE-9933 and GENE-633 are false negatives caused by too little data.** They
  really changed, but 15 and 13 reads in total cannot show it reliably. DESeq2
  tested both and gave FDRs of 0.10 and 1.00, and edgeR filtered both out. This is
  the "low information" situation from the course page.
- **GENE-61** shows what is needed to be detected: thousands of reads, a large
  change, and replicates that agree.

## Do edgeR and DESeq2 give the same results?

Mostly, but not exactly. For seed 84, **every one of edgeR's 50 significant genes
is also significant in DESeq2**, and DESeq2 adds 25 more (11 TP, 14 FP). That
pattern holds across seeds: in 11 runs, at most 1 edgeR call per run was missing
from DESeq2's list.

The two methods differ mostly in which genes they test:

- **edgeR** (`filterByExpr`) removes more low-count genes and uses a conservative
  quasi-likelihood test. Its p-values are much larger: the smallest FDR for seed
  84 is 1.7×10⁻⁴, while DESeq2's is 3×10⁻⁸⁹.
- **DESeq2** (`rowSums ≥ 10`) tests about 600 more genes, which gives it more true
  positives and more false positives.

## Which method is more accurate?

Over 11 seeds (from `results/summary_by_method.csv`):

| Method | TP | FP | FN | Precision | Observed false discovery | Recall | F1 | MCC |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| edgeR | 63.4 | 2.8 | 109.2 | 0.956 | **4.4%** | 0.367 | 0.529 | 0.588 |
| DESeq2 | 73.0 | 13.1 | 99.5 | 0.846 | **15.4%** | 0.423 | 0.563 | 0.593 |

(means; MCC ranges 0.506–0.643 for edgeR and 0.510–0.647 for DESeq2)

**It depends on what "accurate" means.**

- **edgeR's calls can be trusted more.** Its observed false discovery rate (4.4%)
  matches the 5% it promises. DESeq2's is 15.4%, three times the nominal rate, and
  above 5% in every one of the 11 seeds.
- **DESeq2 finds more of the real changes:** recall 0.42 vs 0.37.
- **On the single MCC score they are almost tied.** DESeq2 is slightly higher on
  average (0.593 vs 0.588) and in 9 of 11 seeds, but the difference is much
  smaller than the variation between seeds.

If I had to choose one for this kind of data, I would choose **edgeR**. A list of
significant genes is only useful if its FDR is honest, and DESeq2's is not here.
If I wanted DESeq2's sensitivity, I would add a minimum-expression filter like
edgeR's.

## If I rerun the simulation, do I get the same results?

- **With the same seed, yes, exactly.** I re-ran seed 84 from scratch. The
  simulated counts and both DE result files were byte-for-byte identical (same
  MD5 checksums).
- **With a different seed, no.** Running without `-s` picks a random seed (it
  picked 24). Each seed changes a different set of 154–185 genes, and the counts
  change from run to run:

| | edgeR TP | edgeR FP | DESeq2 TP | DESeq2 FP | MCC edgeR | MCC DESeq2 |
|---|---|---|---|---|---|---|
| range over 11 seeds | 46–78 | 0–4 | 57–86 | 9–18 | 0.506–0.643 | 0.510–0.647 |

Seed 84, the course example, was actually the **worst** seed for both methods. A
single simulation is one sample from a distribution, so comparing methods needs
several seeds. Otherwise one lucky or unlucky draw decides the result.

## Summary

- At seed 84: edgeR had **46 TP, 4 FP, 9,833 TN, 117 FN**, and DESeq2 had
  **57 TP, 18 FP, 9,819 TN, 106 FN**.
- Most false negatives are genes with too few reads to detect a change. The rest
  are genes the methods tested but couldn't confirm, plus (for edgeR) genes its
  stricter filter removed. Some false positives are real chance differences that
  no method could avoid. DESeq2's additional false positives come mostly from
  its less conservative p-values, and only a few from low-count genes.
- edgeR's significant list is almost a subset of DESeq2's. edgeR keeps its
  promised 5% false discovery rate, while DESeq2 finds more true changes but runs
  at about 15%.
- On MCC the two are nearly tied (0.588 vs 0.593). Results are exactly
  reproducible with the same seed and vary substantially between seeds.
