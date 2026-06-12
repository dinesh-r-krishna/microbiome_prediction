# Phylogeny-based Prediction of Seed Bacterial Microbiome Composition Using Machine Learning

This repository provides the implementation and data for the manuscript:
**"Phylogeny-based prediction of seed bacterial microbiome composition using machine learning."**

## Overview

We demonstrate that plant nuclear ITS-derived host relatedness can partially
predict seed-associated bacterial community composition across 61 plant
species. Models based on pairwise Hamming distances (HD-KNN, HD-GPR, HD-SVR)
are evaluated using a leave-one-species-out benchmark on 372 OTUs retained
after intra-species coefficient of variation (CV < 0.5) filtering from an
initial 11,739 OTUs.

**Important clarifications:**
- "Host relatedness" is derived from plant nuclear ITS sequences (a neutral
  evolutionary marker). ITS does not directly drive microbiome assembly;
  instead, ITS-derived host relatedness covaries with seed-associated
  bacterial community composition.
- Microbial profiles are based on bacterial 16S rRNA V4 amplicon sequencing.
- This study is limited to seed-associated bacterial communities. Results
  should not be directly generalised to other compartments (e.g.,
  rhizosphere, phyllosphere) or kingdoms (e.g., fungi).

## Repository Structure

```
├── code/                    # Original analysis scripts
├── code/revision/           # Revision-specific analyses (added after peer review)
├── data/                    # Input data (OTU tables, ITS sequences, metadata)
├── results/                 # Original benchmark results
├── results/revision/        # Revision analysis outputs (tables, logs)
├── figures/                 # Original manuscript figures
├── figures/revision/        # Revision supplementary figures
├── LICENSE
└── README.md
```

## Reproduce Results

### Original Analysis

1. Install and load required packages:
   ```r
   source("code/required_packages.R")
   ```
2. Load helper functions:
   ```r
   source("code/helper_functions.R")
   ```
3. Preprocess data:
   ```r
   source("code/data_preparation.R")
   ```
4. Run model benchmark (nested cross-validation):
   ```r
   source("code/benchmark.R")
   ```
5. Reproduce original figures and tables:
   ```r
   source("code/analysis_sec_4_1_statistic.R")
   source("code/analysis_sec_4_2_comp.R")
   source("code/analysis_sec_4_3_knn.R")
   ```

### Revision Analyses

The following scripts were added during manuscript revision to address reviewer
comments. They should be run after Steps 1–4 above.

6. **OTU filtering sensitivity and characterisation:**
   ```r
   source("code/revision/revision_otu_filter_sensitivity.R")
   ```
   Produces: CV threshold sweep, taxonomy characterisation of retained vs
   discarded OTUs, core microbiome enrichment, Pseudomonas-specific analysis,
   and JSD sensitivity to filtering threshold.

7. **Baseline and null model comparisons:**
   ```r
   source("code/revision/revision_baseline_comparison.R")
   ```
   Produces: Global Mean, All-neighbour KNN, Family/group Mean, Euclidean KNN
   (k=5), and Permuted HD-KNN null model (100 permutations, k=5) comparisons.

8. **Oryza-exclusion sensitivity analysis:**
   ```r
   source("code/revision/revision_oryza_exclusion.R")
   ```
   Produces: Host representation summary, group-level JSD comparison with
   and without Oryza species, statistical tests, and diagnostic figures.

9. **High-resolution figure export** (optional):
   ```r
   source("code/revision/revision_export_figures.R")
   ```

### Expected Outputs

| Analysis | Key output | Location |
|----------|-----------|----------|
| Original benchmark | HD-KNN JSD = 0.276 ± 0.171 | `results/` |
| CV threshold sweep | 372 OTUs at CV < 0.5 | `results/revision/tables/S1_*.csv` |
| Baseline comparison | Global Mean JSD = 0.418, HD-KNN JSD = 0.276 | `results/revision/tables/R1_*.csv` |
| Permutation null | Null JSD = 0.456, empirical p = 0.0099 | `results/revision/tables/R1_*.csv` |
| Oryza exclusion | Poaceae JSD with Oryza = 0.179, without = 0.242 | `results/revision/tables/R2_*.csv` |

## Citation

[Manuscript citation to be added after publication]

## License

This project is licensed under the MIT License — see the [LICENSE](LICENSE) file for details.
