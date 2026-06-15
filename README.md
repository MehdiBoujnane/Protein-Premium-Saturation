# Protein Premium Under Attribute Saturation

**MSc BAM Thesis - Rotterdam School of Management, Erasmus University (2026)**

*The Protein Premium Under Attribute Saturation: Signaling Value, Market Diffusion, and Nutritional Trade-offs in Protein-Enriched Food Products*.

------------------------------------------------------------------------

## Description

This repository contains the R analysis script, output figures, and documentation for my MSc BAM thesis: R analysis code for a Choice-Based Conjoint (CBC) experiment testing whether the WTP premium for protein claim labels erodes as those claims proliferate across the Dutch protein bar market (N = 263).

**Key findings:** Claim WTP declines \~25% under high saturation. Protein content retains its premium regardless. Protein claims amplify rather than attenuate the sugar penalty.

------------------------------------------------------------------------

## Repository Structure

```         
Protein-Premium-Saturation/
├── README.md
├── Analysis.R              - Full pipeline: cleaning, models, WTP
├── Data/
│   └── README.md           - Data availability statement
└── Outputs/
    ├── Figure1_WTP_estimates.png
    ├── Figure2_H4_saturation.png
    └── Figure3_H3b_sugar_claim.png
```

------------------------------------------------------------------------

## Requirements

``` r
install.packages(c("tidyverse", "logitr", "ggplot2"))
```

------------------------------------------------------------------------

## How to Run

1.  Place the Qualtrics CSV in the same directory as `Analysis.R`
2.  Run `Analysis.R` in RStudio – estimated runtime 5–10 minutes

------------------------------------------------------------------------

## Data Sources

-   **Survey data:** Qualtrics (primary data, May 2026) – not included, available on request
-   **Conjoint design:** Generated in R using `idefix` – full design matrix in `Analysis.R` Section 6
