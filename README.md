# SuSiE-rRSS Manuscript Resources

Code and data to reproduce figures in the SuSiE-rRSS manuscript, *Robust fine-mapping of molecular and complex traits with shareable LD references*.

SuSiE-rRSS is implemented inside the R package [susieR](https://github.com/stephenslab/susieR) (version 2.0.0 or later), as the `R_finite` and `R_mismatch` options of `susie_rss()`. There is no separate SuSiE-rRSS package.

## About SuSiE-rRSS

SuSiE-rRSS extends SuSiE-RSS fine-mapping from summary statistics to LD references that are finite or come from a different population than the study. It adjusts each single effect for the uncertainty of the reference LD, checks whether the remaining mismatch is reliable, and reports a single effect model (SER fallback) when it is not. It works with reference panels, shareable genotype sketches and mixtures of several references. susieR is released under the BSD 3-Clause license.

## Repository Structure

This repository contains the code and data used to generate all figures from our manuscript, available at: https://github.com/StatFunGen/rrss-paper

- **Analysis**: `analysis/` contains the simulation and real-data analysis notebooks, run on a computing cluster. They are listed by figure in `analysis/README.md` and can be found in github repo.

- **Post-processing**: `post_processing/Figure_N/` summarizes the analysis results into the data behind each figure.

- **Main Figures**: Each figure folder (e.g. `Main_Figures/Figure_2/`) has one notebook per panel, a `data` folder with the saved results the notebooks load, and a `figures` folder with the PDF of each panel.

- **Extended Data Figures** and **Supplementary Figures**: Same for the Extended Data and Supplementary Figures.

- **Reproducibility**: `reproducibility/` reproduces RSparsePro with susieR (Figure S16).

## Getting Started

To navigate this resource, use the table of contents in the left sidebar. Each figure section contains notebooks that allow you to:

1. View the code used to draw each panel
2. Examine the data associated with the figures
3. Reproduce the visualizations

## System Requirements and Installation

- R (>= 3.0.2) and a C++ compiler. No non-standard hardware is required.
- Tested with susieR 2.0.0 on R 4.3.3 (macOS, Apple silicon) and R 4.5.2 (Linux).
- The figure notebooks use R with the `tidyverse` packages.

```r
install.packages("remotes")
remotes::install_github("stephenslab/susieR")
```

Typical install time on a desktop computer is under one minute.

## Demo and Instructions for Use

The susieR vignette [Modeling and Accounting for LD Reference Mismatch in Summary Statistics Fine-mapping](https://stephenslab.github.io/susieR/articles/rss_mismatch.html) runs SuSiE-rRSS on simulated data bundled with susieR (`data(rss_mismatch_cases)`), covering allele flips, a mismatched reference panel or genotype sketch, SER fallback and multiple reference panels. It runs in about 5 seconds on a desktop computer.

```r
library(susieR)
# z: z-scores; R: reference LD from B individuals; n: GWAS sample size
fit <- susie_rss(z = z, R = R, n = n, R_finite = B, R_mismatch = "eb_mix")
# with a genotype sketch X (B rows) instead of R
fit <- susie_rss(z = z, X = X, n = n, R_finite = nrow(X), R_mismatch = "eb_mix")
# if SER fallback is flagged, report the single effect model
if (fit$R_finite_diagnostics$SER_fallback) fit <- fit$R_finite_diagnostics$ser_model
```

## License

This repository is released under the BSD 3-Clause license, the same as susieR.

## Citation

Official citation pending.
