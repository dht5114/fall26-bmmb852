# Week 06 - Evaluate structural variants

I loaded the five paired-end BAM files in IGV against the Ebola virus reference
genome and inferred the variation in each sample. Each conclusion is also backed
by counts from `samtools`.

| | |
|---|---|
| Reference | [ebola-1976.fa](https://data.biostarhandbook.com/courses/2026-appbio/igv/fasta/ebola-1976.fa), Zaire ebolavirus Yambuku-Mayinga 1976, `NC_002549.1`, 18,959 bp |
| Samples | `sample_1.bam` … `sample_5.bam`, from the [course data](https://data.biostarhandbook.com/courses/2026-appbio/igv/bam/) |
| Reads | 2×100 bp paired-end, aligned with `bwa mem`, fragment size about 500 bp (SD about 10 bp) |
| IGV settings for SVs | View as pairs, color by insert size, group by pair orientation, squished |

## Summary

| Sample | Type of variation | Where |
|---|---|---|
| 1 | Small variants only: 3 SNVs, 2 small insertions, 1 small deletion | 736, 1522, 2092, 2438, 7958, 14951 |
| 2 | The same small variants as sample 1, plus many sequencing errors; no SV | whole genome |
| 3 | Tandem duplications (copy-number gains) | 1,001–2,000 (×2), 3,001–4,000 (×3), 5,001–6,000 (×2) |
| 4 | Inversion | 5,001–6,000 |
| 5 | Translocation: two neighbouring 1 kb segments swap places | 5,001–6,000 and 6,001–7,000 |

## Sample 1: SNVs and small indels

Coverage is even at about 20× across the genome. All 2,000 pairs point toward each
other and have the expected ~500 bp insert, so there is no structural variant.
Base qualities are high (Q40) and only 0.03% of bases mismatch. The variation
is a handful of small changes that the same position shows in many reads:

| Position | Change | Reads with it |
|---|---|---|
| 736 | SNV T→G | 23 of 23 |
| 1522 | 3 bp insertion (TGG) | 8 of 14 |
| 2092 | SNV T→A | 14 of 22 |
| 2438 | SNV A→G | 19 of 19 |
| 7958 | 1 bp deletion (A) | 16 of 34 |
| 14951 | 1 bp insertion (T) | 17 of 18 |

Three are in every read. The other three are in about half the reads, so the
sample is a mix of two versions of the genome there (heterozygous, or two strains).

![sample 1, SNV at 736](images/sample_1_snv.png)

![sample 1, deletion at 7958](images/sample_1_deletion.png)

## Sample 2: no new variation, just noisy reads

Sample 2 has the same coverage profile as sample 1 and the same six small
variants, also with no discordant pairs or split reads. The difference is in read
quality. Every base has a low quality (Q15), and about 3% of bases mismatch the
reference: 8,614 positions have at least one mismatch, but only 7 positions
have a mismatch in at least half of the reads, and those are the known variants. The
coloured bases in IGV are scattered at random and not stacked in columns, so
they are sequencing errors and not variation. The lesson is that a high error
rate looks busy but does not change what the sample's genome is.

![sample 2, same region as above](images/sample_2_noise.png)

## Sample 3: tandem duplications

Coverage is about 45× in most of the genome but steps up in three blocks:
about 90× at 1,001–2,000, about 135× at 3,001–4,000 and about 90× at
5,001–6,000. So these blocks have 2, 3 and 2 copies. The edges of every block
have soft-clipped reads (24 at 1,000, 48 at 3,000, 20 at 5,001) and 347 pairs
point away from each other (RL group in IGV) with both mates inside the same
block. That is the signature of a **tandem duplication**: in the sample, the end
of a block is joined to its own start, so a fragment across that junction maps
"outward" on the reference. The 3,001–4,000 block has twice as many of these pairs,
which fits two extra copies. Base quality is Q20 and about 1% of bases
mismatch at random, but no position has a consistent SNV.

![sample 3](images/sample_3_duplications.png)

## Sample 4: inversion

Coverage is flat at about 55×, so no DNA was gained or lost. Instead 215 pairs
have both mates on the same strand (LL and RR groups in IGV, shown red because
their insert size is also wrong). They connect 4,500–5,000 with 5,500–6,000 (LL)
and 5,000–5,250 with 6,000–6,250 (RR). Soft-clipped reads pile up at exactly
5,001 and 6,001. Pairs whose mates point the same way, at both ends of one segment,
are the pattern of an **inversion**: the segment 5,001–6,000 is reversed
in the sample.

![sample 4](images/sample_4_inversion.png)

## Sample 5: translocation

Coverage is again flat and no pairs are on the same strand, so nothing is lost,
gained or reversed. But the insert-size SD jumps from 10 bp to 228 bp. There are
three breakpoints with split reads, at 5,001, 6,001 and 7,001, and two kinds of
unusual pairs:

- normal-facing pairs about 1,500 bp apart, linking 4,500–5,000 to 6,000–6,500
  and 5,500–6,000 to 7,000–7,500;
- 110 outward-facing pairs (RL group) linking 6,500–7,000 back to 5,000–5,500.

Calling the segments A (…–5,000), B (5,001–6,000), C (6,001–7,000) and
D (7,001–…), the sample reads **A C B D**. Joining A to C and B to D gives the
long pairs; C followed by B gives the outward pairs. This is the
translocation from the course figure, here within the one chromosome: B and C
have swapped places (equivalently, a 1 kb segment has moved by 1 kb).

![sample 5](images/sample_5_translocation.png)

## How to reproduce

The tools are in the `bioinfo` environment (`samtools`, `curl`, `nc`).

```bash
micromamba activate bioinfo
make data      # download the reference and BAMs, and index them
make stats     # print the error rate, insert size, pair orientation, coverage and clip sites
make igv       # with IGV open, save the snapshots to images/
```

To look by hand, load `fasta/ebola-1976.fa` with *Genomes → Load Genome from
URL* (or file), load each BAM, then right-click the track and choose
*View as pairs*, *Color alignments by → insert size*, and
*Group alignments by → pair orientation*.
