# Week 14 - Generate plots

I wrote two scripts that draw a **PCA plot** and a **heatmap** from a design and
a count matrix, ran the course scripts on the same data, and compared them.

| | |
|---|---|
| Data | MRSA (*S. aureus* USA300), 3 untreated samples (**NT**) and 3 treated with sodium propionate (**NaP**), 2,928 genes |
| Source | BioProject PRJNA887926, published by [Im et al., 2022](https://doi.org/10.3389/fmicb.2022.1063650) (found through PubMed) |
| My scripts | [src/plot_pca.r](src/plot_pca.r), [src/plot_heatmap.r](src/plot_heatmap.r), [src/robustness.r](src/robustness.r) |
| Course scripts | [src/pca.r](src/pca.r), [src/heatmap.r](src/heatmap.r), [src/edger.r](src/edger.r), unchanged |
| Outputs | `plots/` (my plots, and the course plots as `course_*`), `results/` (sample coordinates, robustness table) |

**In short:** the experiment worked technically. Treatment explains 85% of the
variance, replicates agree, and the result survives removing any one sample. But
the **direction** of the changes is the opposite of what the paper reports, which
the plots alone cannot reveal.

## How to run

The packages go in the `stats` environment from the last two weeks:

```bash
micromamba install -n stats -c conda-forge -c bioconda bioconductor-edger bioconductor-deseq2 bioconductor-complexheatmap r-ggrepel r-patchwork r-optparse
micromamba activate stats
```

Then:

```bash
make all          # download the data, run edgeR, draw every plot (about 45 seconds)
```

Single steps are `make data`, `de`, `pca`, `heatmap`, `course` and `robustness`.
Settings can be changed on the command line, for example `make pca EXT=pdf` or
`make heatmap LFC=2`. Every script prints its options with `-h`.

## What I see

### PCA

![PCA of all genes](plots/pca_all.png)

- **The groups separate completely** along PC1, with no overlap.
- **PC1 holds 85% of the variance.** With six samples, random data would give
  about 20% per component (100% / 5). PC2 has only 7%.
- **Replicates sit together.** Samples from different groups are on average 2.9
  times further apart than samples from the same group.
- **NT3 stands apart** from NT1 and NT2, but only along PC2, the small
  component. It is still clearly an untreated sample.

I also ran the PCA on the differentially expressed (DE) genes (FDR < 0.05, from
edgeR) and on the rest:

| Genes | Number | PC1 | PC2 | Between / within group distance |
|---|---:|---:|---:|---:|
| [all](plots/pca_all.png) | 1,806 | 85.2% | 6.8% | 2.9 |
| [DE](plots/pca_de.png) | 972 | 92.1% | 3.9% | 4.1 |
| [not DE](plots/pca_nonde.png) | 825 | 32.7% | 26.9% | 1.1 |

In the genes that are not DE, the largest pattern is no longer the treatment. It
is NT3 against everything else. The groups still separate along PC2, so some small
treatment effects probably missed the FDR cutoff.

### Heatmap

![Heatmap of the DE genes](plots/heatmap_de.png)

- **Two clean blocks:** 219 genes are higher and 273 are lower in NaP, and
  nearly every gene agrees across all three replicates.
- **NT3 is the least consistent column**, with paler or darker bands than NT1 and
  NT2. This matches the PCA.
- **The lower block has the larger changes**, as the bars on the right show. Many
  of its genes are for virulence (*hyl*, *sbi*, *scn*, *lukH*, the *spl* proteases) or
  for making riboflavin and threonine (*ribB*, *ribD*, *thrB*, *thrC*).
- **The higher block** includes genes that break down sugar (*gap*, *tpiA*, *gpmI*, *eno*).

A heatmap of DE genes always shows two blocks, because the genes were chosen for
differing between the groups. So I also drew the
[500 most variable genes](plots/heatmap_variable.png), chosen without looking at
the groups. The same two sample clusters appear, which is the stronger evidence.

## Does this look like a successful experiment?

**Yes, technically.** The treatment has a large effect, far bigger than the
differences between replicates. Of the 1,797 genes tested, 972 (54%) are DE.

## Does the data seem robust?

**Yes.** `make robustness` runs three checks ([results/robustness.csv](results/robustness.csv)):

| Check | Result |
|---|---|
| Correlation between samples | 0.975 to 0.988 within groups, 0.853 to 0.868 between groups |
| Remove any one sample and rerun edgeR | 84% to 93% of the 972 DE genes are found again, in the same direction |
| Put samples in the wrong groups (all 9 balanced ways) | 0 DE genes every time |

Removing NT3 gives the *most* DE genes (1,039), so it adds some noise. I kept it
because it agrees with its group and I have no independent reason to drop it.

The third check is weaker than it looks. Mixing treated and untreated samples makes
both wrong groups very variable, and that alone hides differences.

Other limits: there are only three replicates per group, and the matrix has about
0.8 million reads per sample, while the archive lists about 15.6 million read pairs.
About 1,100 genes had too few reads to test.

### The direction does not match the paper

I compared the DE genes with the paper, and they point the **opposite** way:

| | Paper | This matrix (NaP vs NT) |
|---|---|---|
| Genes changed at least 4-fold, p < 0.05 | 131 up, 40 down | 43 up, 105 down |
| *purD, purF, purH, purL, purM, purN, purQ* | up | all down |
| *ribD, ribE* | up | both down |
| *thrB, thrC* | up | both down |
| *gpmI, gcvT, betB* | down | all up |

The sample names are not the cause on our side: the design file, the sequencing
archive and the paper's Table 1 agree on which run is NT1, NT2 and so on. Either the
samples were swapped before they were named, or the paper's comparison was
reversed. I cannot tell which from this data.

PCA and heatmaps cannot catch this. They show *that* the groups differ, and look
just as good with the labels exchanged. I would contact the authors before saying
that propionate raises or lowers any of these genes.

## Comparison with the course scripts

| | Course | Mine |
|---|---|---|
| PCA | ![](plots/course_pca.png) | ![](plots/pca_all.png) |
| Heatmap | ![](plots/course_heatmap.png) | ![](plots/heatmap_de.png) |

**The conclusions are the same:** the groups separate on PC1, NT3 stands apart on
PC2, and the DE genes form two blocks.

**The PCA numbers differ for a known reason.** The course script shows 92% on
PC1 and mine shows 85%, because it uses the 500 most variable genes and I use all
of them. With the same 500 genes (`Rscript src/plot_pca.r -t 500`) mine gives the
same 92.3% and 4.0%.

### What I improved

**PCA**

1. **All genes by default.** The 500 most variable genes are the ones most likely
   to separate the groups, which makes the first component look larger.
2. **A second panel with every component** and the 20% line expected for random
   data, so the percentages can be judged on the plot.
3. **Genes are selected after normalization.** For DE genes, the course script takes
   edgeR's already normalized counts and normalizes them again using only the selected
   genes. Mine normalizes the raw counts of all genes once, so the three PCA plots
   share one scale.
4. **Readable labels.** They no longer overlap, as NT1 and NT2 do in the
   [course DE plot](plots/course_pca_de.png), and the groups also differ in shape.
5. **No wasted space.** The height is fitted to the data. The course plot is about
   half empty.

**Heatmap**

1. **Log-like scale before the z-scores.** The course script uses normalized counts
   directly, where one high sample can dominate a gene.
2. **A fold change cutoff.** 480 of the 972 DE genes change less than 2-fold, but
   z-scores make them look as strong as the rest. I drop them by default.
3. **Fold change bars** beside the rows. Z-scores hide how big a change is.
4. **Useful gene names.** The course script labels evenly spaced rows, often
   with a locus tag such as SAUSA300_RS09690. I label the most significant named
   genes, 15 in each direction.
5. **A version chosen without the groups** (`-g variable`), as a fair test.

**Both**

- **Group colors come from the design file**, so blue is NT and orange is NaP in every
  plot. The course plots ignore that column and use different colors in the PCA
  and the heatmap. My heatmap uses purple and green for the values, so that they
  are not confused with the group colors.

### What is still better in the course scripts

They are simpler, they can color by any design column, and the heatmap shows the
gene tree, which I left out.
