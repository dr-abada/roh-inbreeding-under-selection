# Runs of homozygosity and inbreeding under selection

How does selection change inbreeding and genetic diversity, and what do runs of homozygosity (ROH)
show that a pedigree cannot? This project follows a simulated livestock population selected over
12 generations and measures its inbreeding in three ways:

1. **Pedigree inbreeding (F_ped)**, from the numerator relationship matrix A built with the tabular method.
2. **Inbreeding reported by the simulation (F_sim)**, as a reference.
3. **Genomic inbreeding from runs of homozygosity (F_ROH)**, detected with `detectRUNS`.

It then splits F_ROH into ROH length classes, to separate recent inbreeding caused by selection from
older shared ancestry. Finally it looks for **ROH islands**, genome regions homozygous in many
animals, and checks whether they form around the largest-effect QTL.

## Why it matters

When a breeding programme selects strongly, especially on a single major gene, relatedness rises
and diversity is lost around the selected locus and across the genome. Genomic measures such as
F_ROH show this loss directly. They can be used to manage it while selection goes on.

## Data: simulated breeding scheme (MoBPS)

| Parameter | Value |
|---|---|
| Genome | 4 chromosomes of 200 Mb (2 Morgans each), 20,800 SNPs, one SNP every ~38 kb |
| Trait | One additive trait, about 800 QTL, h² = 0.35 |
| Breeding scheme | 12 generations × 500 animals, selection on phenotype |
| Selection intensity | 25 sires and 125 dams out of 250 male and 250 female candidates per generation |
| Genotyped | Generations 9–12 (2,000 animals) |

## Methods

- **ROH detection:** consecutive-runs method, at least 30 SNPs and 1 Mb, at most 1 heterozygous SNP per run.
- **F_ROH** = total length of an animal's ROH ÷ length of the genome covered by SNPs.
- **Length classes:** 1–2, 2–4, 4–8, 8–16 and >16 Mb. The expected length of a ROH from a common
  ancestor g generations ago is about 100 / (2g) cM, and 1 cM ≈ 1 Mb here, so long ROH mean recent inbreeding.
- **ROH islands:** share of animals in a ROH at each SNP; SNPs in the top 1% are islands. They are
  compared with the positions of the 10 largest QTL.

## Results

![Inbreeding measures by generation](results/inbreeding_measures_by_generation.png)

- **Inbreeding rises steadily under selection.** From generation 9 to 12, mean pedigree inbreeding
  goes from 0.042 to 0.068 and mean F_ROH from 0.140 to 0.170.
- **F_ROH is much higher than F_ped** because ROH also capture homozygosity inherited from before the
  pedigree founders, who come from a small simulated population.
- **The genomic measures agree with each other better than with the pedigree:** the correlation of
  F_ROH is 0.90 with F_sim and 0.57 with F_ped. Animals with the same pedigree inbreeding differ in
  realised homozygosity because of Mendelian sampling.

![Genomic vs pedigree inbreeding](results/Froh_vs_Fped.png)

![F_ROH by ROH length class](results/Froh_by_length_class.png)

- **Most of the new inbreeding comes from long ROH.** ROH longer than 4 Mb account for 85% of the
  increase in F_ROH between generations 9 and 12. Long ROH come from recent common ancestors, so
  this is the inbreeding created by the selection itself.

![ROH islands and the largest QTL](results/roh_islands.png)

- **Four ROH-island regions** were found, on chromosome 1 (around 60–67 Mb) and chromosome 4
  (around 171–183 Mb).
- **None contains one of the 10 largest QTL.** The best-ranked QTL inside an island is 91st out of 801,
  and the best within 2 Mb of an island is 19th. With hundreds of small-effect QTL, selection is spread
  across the genome, and these islands are more likely shaped by drift and founder haplotypes.
- **Selection on a single major gene would look different.** Strong selection on one variant, such as
  the HOXB13 short-tail variant in sheep, is expected to create a clear ROH island around it. This is
  why homozygosity around a target locus should be monitored alongside genome-wide inbreeding.

The full report with code and tables is `analysis/roh_inbreeding_analysis.html` (download it and open it
in a browser). The tables are in `results/`.

## Repository structure

```
├── R/functions.R                          # Pedigree tools: A matrix (tabular method), generations
├── analysis/
│   ├── roh_inbreeding_analysis.Rmd        # ROH detection, inbreeding measures, length classes, ROH islands
│   └── roh_inbreeding_analysis.html       # Rendered report
├── data/                                  # Not included (private course data, see below)
└── results/                               # Figures and tables
```

## How to run

With the course data placed in `data/` (see `data/README.md`):

```r
install.packages(c("detectRUNS", "dplyr", "tidyr", "ggplot2", "rmarkdown"))
rmarkdown::render("analysis/roh_inbreeding_analysis.Rmd")
```

## Data availability and disclaimer

The data used in this project (pedigree, genotypes and QTL effects) were provided within the MSc
PRIAM course (Université Paris-Saclay / AgroParisTech / INRAE) and are **not publicly available**.
They are therefore not included in this repository. The code is shared to document the methods
and the analysis workflow only.

This project was carried out **for academic training purposes only**. The results come from a
simulated population and do not describe any real animal population or breeding programme.

## Context and credits

This project builds on the quantitative genetics practicals of the MSc Predictive and Integrative
Animal Biology (PRIAM, Université Paris-Saclay / AgroParisTech / INRAE, 2026). The population was
simulated during the course, and the pedigree functions in `R/functions.R` were provided by the
course instructors.

Related project: [genetic-genomic-evaluation-BLUP-GBLUP](https://github.com/dr-abada/genetic-genomic-evaluation-BLUP-GBLUP)

Author: **Ali ABADA** (DVM, MSc PRIAM) · [github.com/dr-abada](https://github.com/dr-abada)
