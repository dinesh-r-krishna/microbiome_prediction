# results/revision/tables/ — Revision Analysis Output Tables

## Table–to–Supplementary Mapping

| CSV file | Excel sheet | Supplementary Table |
|----------|-------------|-------------------|
| `S1_otu_threshold_sweep.csv` | S5 | Supplementary Table S5 |
| `S4_abundance_coverage.csv` | S6 | Supplementary Table S6 |
| `S7_jsd_sensitivity_FIXED.csv` | S7 | Supplementary Table S7 |
| `R1_baseline_model_comparison.csv` | S8 | Supplementary Table S8 |
| `R1_baseline_statistical_tests.csv` | S9 | Supplementary Table S9 |
| `S2_phylum_composition.csv` | S10 | Supplementary Table S10 |
| `S3a_genus_retained.csv` | S11 | Supplementary Table S11 |
| `S3b_genus_discarded.csv` | S12 | Supplementary Table S12 |
| `S5_core_enrichment.csv` | S13 | Supplementary Table S13 |
| `S6_pseudomonas_breakdown.csv` | S14 | Supplementary Table S14 |
| `S6b_high_mae_otu_taxonomy.csv` | S15 | Supplementary Table S15 |
| `R2_host_representation_summary.csv` | S16 | Supplementary Table S16 |
| `R2_oryza_group_performance_summary.csv` | S17 | Supplementary Table S17 |
| `R2_oryza_statistical_tests.csv` | S18 | Supplementary Table S18 |
| `R2_species_sample_count_summary.csv` | S19 | Supplementary Table S19 |

## Additional files (intermediate / supporting)

| CSV file | Description |
|----------|-------------|
| `R1_baseline_per_species.csv` | Per-species JSD for all baselines and HD models |
| `R1_permutation_jsd_distribution.csv` | JSD values across 100 permutation runs |
| `R2_oryza_group_per_species_jsd.csv` | Per-species JSD with group flags |
| `S0_filter_summary_stats.csv` | Summary statistics for the CV filtering |
| `S5b_fisher_core_enrichment.csv` | Fisher's exact test result for core OTU enrichment |
| `S5c_prevalence_abundance_summary.csv` | Prevalence/abundance characteristics |
| `S8_sample_number_reconciliation.csv` | Sample count reconciliation across species |

Note: Supplementary Tables S1–S4 (hyperparameter settings, top-10 MedAE OTUs,
species-specific k optimization, and the 61-species list) were produced by the
original analysis scripts (`code/`) and are reported directly in the
supplementary document without a separate CSV.
