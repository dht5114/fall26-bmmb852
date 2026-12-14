# Week 15 - Functional enrichment

I found the genes that change when human airway muscle cells are treated with
**dexamethasone**, and tested which biological processes those genes belong to,
using Gene Ontology (GO) terms.

| | |
|---|---|
| Data | Airway smooth muscle cells from 4 donors, each with a control (**Ctrl**) and a dexamethasone (**Dex**) sample; 78,733 genes |
| Source | [Himes et al., 2014](https://doi.org/10.1371/journal.pone.0099625) (found through PubMed) |
| My scripts | [src/edger_paired.r](src/edger_paired.r), [src/enrichment.r](src/enrichment.r), [src/plot_enrichment.r](src/plot_enrichment.r), [src/checks.r](src/checks.r) |
| Course scripts | [src/edger.r](src/edger.r), [src/profiler.r](src/profiler.r), unchanged, for comparison |
| Outputs | [results/ora.csv](results/ora.csv), [results/gsea.csv](results/gsea.csv), [results/checks.csv](results/checks.csv), `plots/` |

## Key results

1. **2,562 genes change** (FDR < 0.05): 1,438 up and 1,124 down in Dex.
2. **The positive control works.** Dexamethasone is a glucocorticoid, and "response
   to glucocorticoid" is enriched among the raised genes with both methods I used.
3. **Raised genes** are enriched for hormone response, cell adhesion, the actin
   cytoskeleton, and glucose uptake and metabolism.
4. **Lowered genes** are enriched for promoting cell movement, and for many broad
   development terms.
5. **The broad picture is solid, but the exact list of terms is not.** The number of
   terms changes a lot with choices that have no single right answer.

## How to run

The packages go in the `stats` environment from the last weeks:

```bash
micromamba install -n stats -c conda-forge -c bioconda bioconductor-edger bioconductor-clusterprofiler bioconductor-org.hs.eg.db r-patchwork r-optparse
micromamba activate stats
```

Then:

```bash
make all          # download, DE genes, enrichment, plots, comparison, checks (about 4 minutes)
```

Single steps are `make data`, `de`, `enrich`, `plots`, `course` and `checks`. Settings
can be changed on the command line, for example `make plots EXT=pdf`. After changing
`FDR`, `LFC` or `ONT`, run `make clean` first. Every script prints its options with `-h`.

## What I did

**1. Differential expression, with the donors paired.** Every donor gave one Ctrl and
one Dex sample, so I compare the two within each donor (`~ celltype + group`). The
course script compares the groups without using the donors:

| Model | Genes with FDR < 0.05 | Up | Down |
|---|---:|---:|---:|
| Unpaired (course script) | 1,161 | 705 | 456 |
| **Paired (mine)** | **2,562** | **1,438** | **1,124** |

Donors differ from each other, and the unpaired model counts that as noise.

**2. Enrichment, in two ways.** Both use GO biological process terms with 10 to 500 genes.

| | Over-representation (ORA) | Gene set enrichment (GSEA) |
|---|---|---|
| Input | genes with FDR < 0.05 and at least a 2-fold change: 397 up, 288 down | all 12,751 tested genes, ranked by the signed test statistic |
| Question | do these genes share a term more often than chance? | do a term's genes gather at one end of the ranking? |
| Terms found (adjusted p < 0.05) | 100 up, 405 down | 56 up, 25 down |
| After removing near copies | 36 up, 72 down | 35 in total |

The background for ORA is the tested genes, not the whole genome, because only a
gene that is expressed in these cells could have been selected. About 10,000 of them
have a GO annotation. The tables list every term, and the column `kept` marks those
that remain after near copies are removed. The plots use only these.

## The plots

### Over-representation

![ORA dot plot and change per donor](plots/ora.png)

- Dots to the right are more strongly enriched, larger dots have more genes, and
  darker dots are more significant.
- On the right is the mean change of the same genes **in each donor**. Every term
  shown moves the same way in all four donors, so no single donor drives a result.
- "Negative regulation of cell migration" is up and "positive regulation of cell
  migration" is down, which suggests that Dex reduces migration. But "positive
  regulation" is also weakly enriched among the raised genes (adjusted p = 0.047), so
  this is a hint and not a conclusion.
- **Significant does not mean relevant.** Terms such as "inner ear morphogenesis",
  "axon guidance" and "cardiac muscle cell contraction" are not about airway cells.
  They come from genes that work in many tissues. *EPHB2* and *NECTIN1*, for example,
  count towards both the ear and the axon term, and *SCN1B* towards both the axon and
  the heart term.

### Gene set enrichment

![GSEA terms](plots/gsea.png)

Hormone response and cell adhesion appear again. GSEA adds glucose import and
metabolism, which ORA did not find. Glucocorticoids
are named after their effect on glucose, so this fits.

![GSEA running scores](plots/gsea_runs.png)

The ticks show where a term's genes are in the ranking. The glucocorticoid genes are
crowded at the raised end. "Sensory organ development" is less clear: its curve rises
at the start *and* at the end, so some of its genes go up while more go down. The
table would only say "down".

## How far can I trust this?

`make checks` tests the results ([results/checks.csv](results/checks.csv)):

| Check | Up | Down |
|---|---:|---:|
| My own hypergeometric test gives the same ORA terms and p-values | yes | yes |
| Random gene lists of the same size that give any term (200 lists) | 1% | 2% |
| **ORA terms, as reported** | **100** | **405** |
| ... with every annotated human gene as background | 149 | 398 |
| ... without the 2-fold cutoff | 517 | 457 |
| ... with the unpaired model | 65 | 306 |
| **GSEA terms, as reported** | **56** | **25** |
| ... over 10 random seeds | 52 to 77 | 23 to 38 |
| ... reported, and passing with all 10 seeds | 45 | 18 |
| Terms found by both ORA and GSEA | 18 | 21 |

- **The calculation is right, and it does not find patterns in random lists.**
- **The choices matter more than the calculation.** Dropping the 2-fold cutoff gives
  five times as many terms for the raised genes. I trust the themes that both methods
  find, not the position of one term in a list.
- **GSEA uses random sampling**, so terms near the cutoff come and go. The positive
  control passed with 9 of 10 seeds. The seed is fixed, so `make all` always gives the
  same tables.
- **GO is incomplete.** *FKBP5*, *PER1*, *TSC22D3* and *KLF15* are among the most strongly
  raised genes. The paper calls *PER1*, *TSC22D3* and *KLF15* well known glucocorticoid
  genes, yet none of the four is in the GO term "response to glucocorticoid".
- Both methods treat genes as independent. Genes that are switched on together are
  not, so the p-values are too optimistic.

## Compared with the course script

`src/profiler.r` finds 237 terms up and 147 down. Of these, 68 and 101 are also in my
tables. It also finds "response to glucocorticoid" among the raised genes (adjusted p = 0.046,
against 0.013 in mine). What I do differently: donors are paired, ORA needs a 2-fold
change, GSEA is added, near copies are removed, and the results are plotted.
