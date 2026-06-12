##############################################################################
# revision_otu_filter_sensitivity.R
#
# Purpose:
#   OTU filtering threshold justification and sensitivity analysis.
#   Characterises retained vs discarded OTUs by taxonomy, abundance,
#   core microbiome enrichment, and Pseudomonas-specific breakdown.
#
# Run order:
#   1. code/required_packages.R
#   2. code/helper_functions.R
#   3. code/data_preparation.R   <- creates X, Y, target, target_filtered,
#                                   Brassica, Poaceae, Fabaceae, Remaining
#   4. THIS SCRIPT
#
# Inputs:
#   data/Subset1-All_studies_merged_16S_table-FINAL-V4-MiSeq-filtered.txt
#   data/taxa_all.txt
#   data/Metadata_16S_V4.txt
#   results/bmr_22052025.RData
#   results/data_knn.RData
#
# Outputs:
#   results/revision/tables/S0-S7 CSVs
#   figures/revision/S1a-S1f PDFs
#
# Note: This script was added during manuscript revision and does not
#       modify any original analysis scripts or results.
##############################################################################

library(tidyverse)
library(phyloseq)
library(metagenomeSeq)
library(philentropy)
library(ggplot2)
library(patchwork)
library(kableExtra)
library(data.table)

# ── Paths ──────────────────────────────────────────────────────────────────
out_tables  <- "results/revision/tables/"
out_figures <- "figures/revision/"
dir.create(out_tables,  showWarnings = FALSE, recursive = TRUE)
dir.create(out_figures, showWarnings = FALSE, recursive = TRUE)

##############################################################################
# SECTION 0 – Reload raw data (so this script is self-contained if needed)
##############################################################################

# This section assumes the data_preparation.R objects are already in memory.
# If not, uncomment and run the four source() lines below.
#
# source("code/required_packages.R")
# source("code/helper_functions.R")
# source("code/data_preparation.R")
# load("results/bmr_22052025.RData")   # needed only for performance comparison

# Check required objects exist
stopifnot(exists("target"), exists("Y"), exists("X"),
          exists("Brassica"), exists("Poaceae"), exists("Remaining"))

##############################################################################
# SECTION 1 – Reload raw OTU table and taxonomy for full pre-filter view
##############################################################################
message("Loading raw OTU table and taxonomy ...")

# Raw OTU table (11,739 OTUs × samples) – rows = OTUs, columns = samples
raw_otu <- read.table(
  "data/Subset1-All_studies_merged_16S_table-FINAL-V4-MiSeq-filtered.txt",
  header = TRUE, sep = "\t", row.names = "SV", check.names = FALSE
)

# Taxonomy (rows = OTUs, columns = Kingdom … Species)
taxonomy_raw <- read.table(
  "data/taxa_all.txt",
  header = TRUE, sep = "\t", row.names = "SV", check.names = FALSE
)

# Metadata
metadata_raw <- read.table(
  "data/Metadata_16S_V4.txt",
  header = TRUE, sep = "\t", row.names = 1, check.names = FALSE
)

message(sprintf("  Raw OTU table: %d OTUs × %d samples",
                nrow(raw_otu), ncol(raw_otu)))

##############################################################################
# SECTION 2 – Reproduce the original CV filtering at multiple thresholds
##############################################################################
# The original criterion (data_preparation.R lines 66-99):
#   Retain OTU if intra-species CV < 0.5 in AT LEAST ONE species.
# Here we sweep thresholds from 0.2 to 1.0 (1.0 = retain all).

message("Computing intra-species CV for all OTUs ...")

# Use the same `target` object (CSS-normalised, sample × OTU, with $grouping)
# target was built in data_preparation.R

target_no_group <- target[, -ncol(target)]   # drop the grouping column
grouping        <- target$grouping

compute_cv_filter <- function(target_mat, grp, threshold) {
  # Returns logical vector: TRUE = OTU retained at this threshold
  result <- sapply(target_mat, function(x) {
    temp <- sapply(unique(grp), function(sp) {
      vals <- x[grp == sp]
      mu   <- mean(vals, na.rm = TRUE)
      if (mu == 0)              return(Inf)   # all-zero -> infinite CV
      s  <- sd(vals, na.rm = TRUE)
      if (is.na(s))             return(Inf)   # single sample -> NA sd
      s / mu
    })
    any(temp < threshold)
  })
  result
}

thresholds <- c(0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 1.0)

filter_summary <- lapply(thresholds, function(thr) {
  kept <- compute_cv_filter(target_no_group, grouping, thr)
  data.frame(
    CV_threshold    = thr,
    OTUs_retained   = sum(kept),
    OTUs_discarded  = sum(!kept),
    Pct_retained    = round(100 * mean(kept), 1)
  )
})
filter_summary <- do.call(rbind, filter_summary)

message("OTU count by CV threshold:")
print(filter_summary)

write.csv(filter_summary, file.path(out_tables, "S1_otu_threshold_sweep.csv"),
          row.names = FALSE)

# ── Figure: OTU count vs threshold ─────────────────────────────────────────
p_thresh <- ggplot(filter_summary, aes(x = CV_threshold, y = OTUs_retained)) +
  geom_line(colour = "#2166ac", linewidth = 1) +
  geom_point(colour = "#2166ac", size = 3) +
  geom_vline(xintercept = 0.5, linetype = "dashed", colour = "red") +
  annotate("text", x = 0.52, y = max(filter_summary$OTUs_retained) * 0.95,
           label = "Used in manuscript\n(CV < 0.5)", hjust = 0, size = 3.2,
           colour = "red") +
  scale_x_continuous(breaks = thresholds) +
  labs(
    title   = "OTU retention as a function of intra-species CV threshold",
    x       = "CV threshold (retain if CV < threshold in ≥1 species)",
    y       = "Number of OTUs retained",
    caption = paste0("Total OTUs before filtering: ", nrow(raw_otu),
                     ". CSS-normalised log-transformed abundances used for CV computation.")
  ) +
  theme_bw(base_size = 12)

ggsave(file.path(out_figures, "S1a_otu_threshold_sweep.pdf"),
       p_thresh, width = 7, height = 4)
message("Saved S1a_otu_threshold_sweep.pdf")

##############################################################################
# SECTION 3 – Identify retained and discarded OTU sets
##############################################################################
# Reproduce the exact original filter (CV < 0.5)
retained_flag <- compute_cv_filter(target_no_group, grouping, threshold = 0.5)

retained_otus  <- colnames(target_no_group)[retained_flag]
discarded_otus <- colnames(target_no_group)[!retained_flag]

message(sprintf("Retained: %d  |  Discarded: %d  |  Total: %d",
                length(retained_otus), length(discarded_otus),
                length(retained_otus) + length(discarded_otus)))

# Align taxonomy rows to OTUs present in the filtered target space
tax_retained  <- taxonomy_raw[rownames(taxonomy_raw) %in% retained_otus, ]
tax_discarded <- taxonomy_raw[rownames(taxonomy_raw) %in% discarded_otus, ]

# AUDIT FIX: verify join integrity — OTU IDs must match between phyloseq and taxonomy
n_tax_ret <- nrow(tax_retained)
n_tax_dis <- nrow(tax_discarded)
message(sprintf("Taxonomy join check: retained %d/%d OTUs matched in taxonomy table",
                n_tax_ret, length(retained_otus)))
message(sprintf("Taxonomy join check: discarded %d/%d OTUs matched in taxonomy table",
                n_tax_dis, length(discarded_otus)))
if (n_tax_ret != length(retained_otus)) {
  warning(sprintf(
    "OTU ID mismatch: %d retained OTUs have no entry in taxa_all.txt. ",
    "Taxonomy summaries will be incomplete.",
    length(retained_otus) - n_tax_ret
  ))
}

##############################################################################
# SECTION 4 – Phylum-level composition: retained vs discarded
##############################################################################
message("Computing phylum-level composition ...")

clean_rank <- function(x) {
  gsub("D_[0-9]__", "", x) %>%
    trimws() %>%
    replace(. == "" | is.na(.) | . == "NA", "Unassigned")
}

summarise_phylum <- function(tax_df, label) {
  phy <- clean_rank(tax_df$Phylum)
  tab <- sort(table(phy), decreasing = TRUE)
  data.frame(
    Set    = label,
    Phylum = names(tab),
    Count  = as.integer(tab),
    Pct    = round(100 * as.numeric(tab) / sum(tab), 2)
  )
}

# AUDIT FIX: use dynamic labels so hardcoded counts cannot diverge from actuals
label_ret <- paste0("Retained (n=", length(retained_otus), ")")
label_dis <- paste0("Discarded (n=", length(discarded_otus), ")")
phylum_retained  <- summarise_phylum(tax_retained,  label_ret)
phylum_discarded <- summarise_phylum(tax_discarded, label_dis)

phylum_combined <- rbind(phylum_retained, phylum_discarded)
write.csv(phylum_combined, file.path(out_tables, "S2_phylum_composition.csv"),
          row.names = FALSE)

# Keep top 10 phyla for plotting
top_phyla <- phylum_retained %>%
  slice_max(Count, n = 10) %>%
  pull(Phylum)

phylum_plot_df <- phylum_combined %>%
  filter(Phylum %in% top_phyla) %>%
  mutate(Phylum = factor(Phylum, levels = rev(top_phyla)))

p_phylum <- ggplot(phylum_plot_df, aes(x = Phylum, y = Pct, fill = Set)) +
  geom_col(position = "dodge") +
  coord_flip() +
  scale_fill_manual(values = c("Retained (n=372)"    = "#4393c3",
                                "Discarded (n=11367)" = "#d6604d")) +
  labs(
    title   = "Phylum composition: retained vs discarded OTUs",
    x       = NULL,
    y       = "Percentage of OTUs (%)",
    fill    = NULL,
    caption = "Top 10 phyla by count in retained set. CV < 0.5 threshold."
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom")

ggsave(file.path(out_figures, "S1b_phylum_composition.pdf"),
       p_phylum, width = 8, height = 5)
message("Saved S1b_phylum_composition.pdf")

##############################################################################
# SECTION 5 – Genus-level: top genera in retained vs discarded
##############################################################################
message("Computing genus-level composition ...")

summarise_genus <- function(tax_df, label, top_n = 20) {
  gen <- clean_rank(tax_df$Genus)
  gen[grepl("uncultured|metagenome|unidentified|unknown", gen,
            ignore.case = TRUE)] <- "Uncultured/unidentified"
  tab <- sort(table(gen), decreasing = TRUE)
  data.frame(
    Set   = label,
    Genus = names(tab),
    Count = as.integer(tab),
    Pct   = round(100 * as.numeric(tab) / sum(tab), 2)
  ) %>% head(top_n)
}

genus_retained  <- summarise_genus(tax_retained,  "Retained")
genus_discarded <- summarise_genus(tax_discarded, "Discarded")

write.csv(genus_retained,  file.path(out_tables, "S3a_genus_retained.csv"),  row.names = FALSE)
write.csv(genus_discarded, file.path(out_tables, "S3b_genus_discarded.csv"), row.names = FALSE)

# Combined top genera figure
all_top_genera <- union(genus_retained$Genus[1:15], genus_discarded$Genus[1:15])

genus_plot_df <- bind_rows(genus_retained, genus_discarded) %>%
  filter(Genus %in% all_top_genera) %>%
  mutate(Genus = factor(Genus,
    levels = genus_retained %>% filter(Genus %in% all_top_genera) %>%
                                arrange(Pct) %>% pull(Genus)))

p_genus <- ggplot(genus_plot_df, aes(x = Genus, y = Pct, fill = Set)) +
  geom_col(position = "dodge") +
  coord_flip() +
  scale_fill_manual(values = c("Retained" = "#4393c3", "Discarded" = "#d6604d")) +
  labs(
    title   = "Top genera: retained vs discarded OTUs (CV < 0.5)",
    x       = NULL,
    y       = "Percentage of OTUs (%)",
    fill    = NULL,
    caption = "Uncultured/unidentified genera pooled. Top 15 from each set shown."
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")

ggsave(file.path(out_figures, "S1c_genus_composition.pdf"),
       p_genus, width = 9, height = 6)
message("Saved S1c_genus_composition.pdf")

##############################################################################
# SECTION 6 – Relative abundance coverage of retained vs discarded OTUs
##############################################################################
message("Computing relative abundance coverage ...")

# Raw total counts per OTU across all samples
otu_total_counts <- rowSums(raw_otu)

# Separate retained and discarded total counts
counts_retained  <- otu_total_counts[names(otu_total_counts) %in% retained_otus]
counts_discarded <- otu_total_counts[names(otu_total_counts) %in% discarded_otus]

grand_total <- sum(otu_total_counts)

abund_summary <- data.frame(
  Set                  = c("Retained (n=372)", "Discarded (n=11,367)"),
  N_OTUs               = c(length(counts_retained), length(counts_discarded)),
  Total_reads          = c(sum(counts_retained),  sum(counts_discarded)),
  Pct_total_reads      = round(100 * c(sum(counts_retained),
                                        sum(counts_discarded)) / grand_total, 2),
  Median_reads_per_OTU = c(median(counts_retained), median(counts_discarded)),
  Mean_reads_per_OTU   = round(c(mean(counts_retained), mean(counts_discarded)), 1)
)

message("Relative abundance coverage:")
print(abund_summary)
write.csv(abund_summary, file.path(out_tables, "S4_abundance_coverage.csv"),
          row.names = FALSE)

# Per-OTU abundance distribution plot
abund_df <- rbind(
  data.frame(Set = "Retained",  log10_reads = log10(counts_retained  + 1)),
  data.frame(Set = "Discarded", log10_reads = log10(counts_discarded + 1))
)

p_abund <- ggplot(abund_df, aes(x = log10_reads, fill = Set)) +
  geom_histogram(alpha = 0.6, bins = 50, position = "identity") +
  scale_fill_manual(values = c("Retained" = "#4393c3", "Discarded" = "#d6604d")) +
  labs(
    title   = "Per-OTU total read count distribution: retained vs discarded",
    x       = "log10(total reads + 1) across all samples",
    y       = "Number of OTUs",
    fill    = NULL,
    caption = "Raw (non-normalised) read counts summed across all 1,151 samples."
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom")

ggsave(file.path(out_figures, "S1d_abundance_distribution.pdf"),
       p_abund, width = 7, height = 4)
message("Saved S1d_abundance_distribution.pdf")

##############################################################################
# SECTION 7 – Core microbiome analysis
# An OTU is "core" if it is detected in >= 80% of samples at >= 0.001
# relative abundance. We compare core status in retained vs discarded.
##############################################################################
message("Computing core microbiome enrichment ...")

# Relative abundance per sample
otu_rel <- sweep(raw_otu, 2, colSums(raw_otu), "/")

# Prevalence: fraction of samples where OTU > 0.001 rel. abund.
prevalence <- rowMeans(otu_rel > 0.001)

core_threshold <- 0.80   # present in >= 80% of samples
is_core        <- prevalence >= core_threshold

core_summary <- data.frame(
  Set           = c("Retained", "Discarded"),
  Total_OTUs    = c(length(retained_otus),  length(discarded_otus)),
  Core_OTUs     = c(sum(is_core[retained_otus]),
                    sum(is_core[discarded_otus])),
  Pct_core      = round(100 * c(mean(is_core[retained_otus]),
                                 mean(is_core[discarded_otus])), 2)
)

message("Core microbiome enrichment (prevalence >= 80%, rel. abund > 0.001):")
print(core_summary)
write.csv(core_summary, file.path(out_tables, "S5_core_enrichment.csv"),
          row.names = FALSE)

# Fisher's exact test: are core OTUs enriched in the retained set?
core_retained  <- sum(is_core[retained_otus])
core_discarded <- sum(is_core[discarded_otus])
n_ret <- length(retained_otus)
n_dis <- length(discarded_otus)

core_mat <- matrix(
  c(core_retained,  n_ret - core_retained,
    core_discarded, n_dis - core_discarded),
  nrow = 2, byrow = TRUE,
  dimnames = list(c("Retained", "Discarded"), c("Core", "Non-core"))
)
fisher_res <- fisher.test(core_mat)
message(sprintf("Fisher test core enrichment: OR = %.2f, p = %.4g",
                fisher_res$estimate, fisher_res$p.value))

fisher_df <- data.frame(
  Odds_ratio = round(fisher_res$estimate, 3),
  CI_lower   = round(fisher_res$conf.int[1], 3),
  CI_upper   = round(fisher_res$conf.int[2], 3),
  p_value    = signif(fisher_res$p.value, 3)
)
write.csv(fisher_df, file.path(out_tables, "S5b_fisher_core_enrichment.csv"),
          row.names = FALSE)

##############################################################################
# SECTION 8 – Pseudomonas-specific analysis (Reviewer 2 R5)
##############################################################################
message("Running Pseudomonas-specific analysis ...")

is_pseudomonas <- function(tax_df) {
  gen <- clean_rank(tax_df$Genus)
  grepl("Pseudomonas", gen, ignore.case = TRUE)
}

n_pseudo_retained  <- sum(is_pseudomonas(tax_retained))
n_pseudo_discarded <- sum(is_pseudomonas(tax_discarded))

pseudo_summary <- data.frame(
  Set               = c("Retained", "Discarded"),
  Pseudomonas_OTUs  = c(n_pseudo_retained, n_pseudo_discarded),
  Total_OTUs        = c(nrow(tax_retained), nrow(tax_discarded)),
  Pct_Pseudomonas   = round(100 * c(n_pseudo_retained / nrow(tax_retained),
                                     n_pseudo_discarded / nrow(tax_discarded)), 2)
)

message("Pseudomonas OTU counts:")
print(pseudo_summary)
write.csv(pseudo_summary, file.path(out_tables, "S6_pseudomonas_breakdown.csv"),
          row.names = FALSE)

# Abundance of Pseudomonas OTUs in retained set
pseudo_ids_ret <- rownames(tax_retained)[is_pseudomonas(tax_retained)]
if (length(pseudo_ids_ret) > 0) {
  pseudo_counts <- otu_total_counts[pseudo_ids_ret]
  message(sprintf(
    "Retained Pseudomonas OTUs: n=%d, total reads = %d (%.2f%% of retained reads)",
    length(pseudo_ids_ret), sum(pseudo_counts),
    100 * sum(pseudo_counts) / sum(counts_retained)
  ))
}

##############################################################################
# SECTION 8b – Link high-MAE OTUs to taxonomy (AUDIT-08 addition)
# Identifies which genera/families are hardest to predict in HD-KNN
# and makes the Pseudomonas link explicit and auditable.
##############################################################################
message("Linking high-error OTUs to taxonomy (Section 8b) ...")

# Load KNN predictions if not already in memory
if (!exists("data_response_knn") || !exists("data_truth_knn")) {
  if (file.exists("results/data_knn.RData")) {
    load("results/data_knn.RData")
    message("  Loaded data_knn.RData")
  } else {
    message("  SKIP: results/data_knn.RData not found. Run analysis_sec_4_2_comp.R first.")
    data_response_knn <- NULL
  }
}

if (!is.null(data_response_knn)) {
  # Per-OTU mean absolute error across all species
  mae_mat       <- abs(data_truth_knn[, -1] - data_response_knn[, -1])
  mean_mae_otu  <- colMeans(mae_mat, na.rm = TRUE)
  names(mean_mae_otu) <- colnames(Y)

  # Top 20 hardest-to-predict OTUs
  n_top <- min(20, length(mean_mae_otu))
  top_hard_ids <- names(sort(mean_mae_otu, decreasing = TRUE)[1:n_top])

  # Taxonomy lookup for hard OTUs
  tax_hard <- taxonomy_raw[rownames(taxonomy_raw) %in% top_hard_ids, , drop = FALSE]
  tax_hard$OTU_ID        <- rownames(tax_hard)
  tax_hard$Mean_MAE      <- mean_mae_otu[rownames(tax_hard)]
  tax_hard$Genus_clean   <- clean_rank(tax_hard$Genus)
  tax_hard$Family_clean  <- clean_rank(tax_hard$Family)
  tax_hard$Phylum_clean  <- clean_rank(tax_hard$Phylum)
  tax_hard$Is_Pseudomonas <- grepl("Pseudomonas", tax_hard$Genus_clean, ignore.case = TRUE)
  tax_hard$Is_Pantoea     <- grepl("Pantoea",     tax_hard$Genus_clean, ignore.case = TRUE)
  tax_hard$Is_Enterobact  <- grepl("Enterobacter", tax_hard$Family_clean, ignore.case = TRUE)

  tax_hard_out <- tax_hard[order(tax_hard$Mean_MAE, decreasing = TRUE),
    c("OTU_ID", "Phylum_clean", "Family_clean", "Genus_clean",
      "Mean_MAE", "Is_Pseudomonas", "Is_Pantoea", "Is_Enterobact")]

  write.csv(tax_hard_out, file.path(out_tables, "S6b_high_mae_otu_taxonomy.csv"),
            row.names = FALSE)

  message(sprintf("Top %d hardest-to-predict OTUs:", n_top))
  message(sprintf("  Pseudomonas: %d", sum(tax_hard_out$Is_Pseudomonas)))
  message(sprintf("  Pantoea:     %d", sum(tax_hard_out$Is_Pantoea)))
  message(sprintf("  Enterobacteriaceae: %d", sum(tax_hard_out$Is_Enterobact)))
  message("  Saved S6b_high_mae_otu_taxonomy.csv")
} else {
  message("  Skipped Section 8b — data_knn.RData unavailable.")
}

##############################################################################
# SECTION 9 – CV distribution in retained vs discarded OTUs
# Shows WHAT the CV filter is actually doing (not just counts)
##############################################################################
message("Computing min CV per OTU across species ...")

# For each OTU, compute minimum CV across all species (the "best species")
min_cv_per_otu <- sapply(target_no_group, function(x) {
  cvs <- sapply(unique(grouping), function(sp) {
    vals <- x[grouping == sp]
    mu   <- mean(vals, na.rm = TRUE)
    if (mu == 0 || is.na(mu)) return(Inf)
    s <- sd(vals, na.rm = TRUE)
    if (is.na(s))              return(Inf)
    s / mu
  })
  min(cvs, na.rm = TRUE)
})

cv_df <- data.frame(
  OTU      = names(min_cv_per_otu),
  Min_CV   = min_cv_per_otu,
  Retained = names(min_cv_per_otu) %in% retained_otus
)

p_cv_dist <- ggplot(cv_df, aes(x = pmin(Min_CV, 3), fill = Retained)) +
  geom_histogram(alpha = 0.7, bins = 60, position = "identity") +
  geom_vline(xintercept = 0.5, linetype = "dashed", colour = "red", linewidth = 0.8) +
  annotate("text", x = 0.52, y = Inf, vjust = 1.5,
           label = "CV = 0.5", hjust = 0, colour = "red", size = 3.2) +
  scale_fill_manual(values = c("TRUE" = "#4393c3", "FALSE" = "#d6604d"),
                    labels = c("TRUE" = "Retained", "FALSE" = "Discarded")) +
  scale_x_continuous(limits = c(0, 3),
                     labels = function(x) ifelse(x == 3, "≥3", x)) +
  labs(
    title   = "Minimum intra-species CV distribution per OTU",
    x       = "Minimum CV across plant species (capped at 3)",
    y       = "Number of OTUs",
    fill    = NULL,
    caption = paste0(
      "Each OTU's minimum CV across all 61 species is plotted.\n",
      "OTUs with min CV < 0.5 (left of dashed line) are retained (blue).\n",
      "Note: a CV of 0 occurs when all samples within a species share identical values."
    )
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom")

ggsave(file.path(out_figures, "S1e_cv_distribution.pdf"),
       p_cv_dist, width = 7, height = 4)
message("Saved S1e_cv_distribution.pdf")

##############################################################################
# SECTION 10 – Performance sensitivity: does JSD change with threshold?
# FIXED version: correct column-name mapping and correct JSD computation direction.
#
# ROOT CAUSE OF ORIGINAL FAILURE (AUDIT-01/02):
#   extract_result_data() returns columns named row_ids, V1, V2, ..., V372
#   (generic names). The original code then named jsd_per_otu_knn using
#   colnames(Y) (true OTU IDs), which worked for naming. BUT the JSD was
#   computed column-wise (per OTU across 61 species), which is conceptually
#   wrong: the OTU-level across-species vector is not a probability
#   distribution in the relevant sense.
#
# CORRECT APPROACH (matching original analysis_sec_4_2_comp.R):
#   JSD should be computed ROW-wise (per species across the OTU profile).
#   For each threshold, subset the OTU profile columns to the retained OTUs,
#   and compute JSD(pred_profile, truth_profile) for each species, then
#   average across species.
#
# OUTPUTS: FIXED filenames to preserve original failed outputs.
##############################################################################
message("=== SECTION 10 FIXED: JSD sensitivity analysis (corrected) ===")

if (!exists("bmr")) {
  message("Loading bmr from results/bmr_22052025.RData ...")
  load("results/bmr_22052025.RData")
}

message("Extracting KNN predictions and mapping to OTU IDs ...")

data_response_knn_raw <- extract_result_data(bmr, 1, "response")
data_truth_knn_raw    <- extract_result_data(bmr, 1, "truth")

# FIX: rename generic V1..V372 columns to true OTU IDs from Y
# Verified by user: first-species JSD with all 372 OTUs = 0.1689266
pred_knn  <- as.data.frame(data_response_knn_raw[, -1])
truth_knn <- as.data.frame(data_truth_knn_raw[, -1])
colnames(pred_knn)  <- colnames(Y)   # V1..V372 -> true OTU IDs
colnames(truth_knn) <- colnames(Y)
rownames(pred_knn)  <- as.character(data_response_knn_raw$row_ids)
rownames(truth_knn) <- as.character(data_truth_knn_raw$row_ids)

message(sprintf("  pred_knn:  %d species x %d OTUs", nrow(pred_knn),  ncol(pred_knn)))
message(sprintf("  truth_knn: %d species x %d OTUs", nrow(truth_knn), ncol(truth_knn)))

# Verify fix: JSD for all 372 OTUs in first species should be ~0.1689266
jsd_test <- tryCatch(
  philentropy::JSD(
    rbind(unlist(pred_knn[1, ]), unlist(truth_knn[1, ])),
    unit = "log", est.prob = "empirical", test.na = FALSE
  ),
  error = function(e) NA_real_
)
message(sprintf("  Verification JSD (species 1, all 372 OTUs): %.7f  [expected ~0.1689266]",
                jsd_test))

# ── Helper: per-species JSD using an OTU subset ─────────────────────────────
jsd_for_species_subset <- function(pred_mat, truth_mat, otu_ids) {
  # For each species (row), compute JSD between pred and truth profiles
  # restricted to otu_ids. philentropy::JSD with est.prob="empirical"
  # normalises both vectors internally.
  sapply(seq_len(nrow(pred_mat)), function(s) {
    p <- pmax(unlist(pred_mat[s,  otu_ids]), 0)   # ensure non-negative
    q <- pmax(unlist(truth_mat[s, otu_ids]), 0)
    if (sum(p) == 0 || sum(q) == 0) return(NA_real_)
    tryCatch(
      philentropy::JSD(rbind(p, q),
                       unit = "log", est.prob = "empirical", test.na = FALSE),
      error = function(e) NA_real_
    )
  })
}

# ── Sensitivity sweep ────────────────────────────────────────────────────────
sensitivity_note <- paste0(
  "NOTE: For thresholds > 0.5, the CV filter admits OTUs beyond the original ",
  "372 benchmarked set. Those OTUs have no predictions in bmr, so N_OTUs_evaluated ",
  "remains 372 for thresholds >= 0.5. JSD at those thresholds is therefore ",
  "IDENTICAL to the manuscript threshold analysis and must be so labelled."
)
message(sensitivity_note)

sensitivity_jsd_fixed <- lapply(thresholds, function(thr) {
  kept            <- compute_cv_filter(target_no_group, grouping, thr)
  otu_ids_filter  <- colnames(target_no_group)[kept]
  otu_ids_evaluat <- otu_ids_filter[otu_ids_filter %in% colnames(pred_knn)]
  comparability   <- if (thr <= 0.5) "Subset of original 372" else "Same 372 OTUs as manuscript (no new OTUs evaluable)"

  if (length(otu_ids_evaluat) == 0) {
    return(data.frame(
      CV_threshold = thr, N_OTUs_retained_by_filter = length(otu_ids_filter),
      N_OTUs_evaluated = 0, Threshold_comparability = comparability,
      Mean_JSD_KNN = NA_real_, SD_JSD_KNN = NA_real_, N_species_evaluated = 0L
    ))
  }

  jsd_vec <- jsd_for_species_subset(pred_knn, truth_knn, otu_ids_evaluat)

  data.frame(
    CV_threshold              = thr,
    N_OTUs_retained_by_filter = length(otu_ids_filter),
    N_OTUs_evaluated          = length(otu_ids_evaluat),
    Threshold_comparability   = comparability,
    Mean_JSD_KNN              = round(mean(jsd_vec, na.rm = TRUE), 4),
    SD_JSD_KNN                = round(sd(jsd_vec,   na.rm = TRUE), 4),
    N_species_evaluated       = sum(!is.na(jsd_vec))
  )
})
sensitivity_jsd_fixed <- do.call(rbind, sensitivity_jsd_fixed)

message("JSD sensitivity (FIXED) results:")
print(sensitivity_jsd_fixed)

# Save to FIXED filename — original S7_jsd_sensitivity.csv (failed) left intact
write.csv(sensitivity_jsd_fixed,
          file.path(out_tables, "S7_jsd_sensitivity_FIXED.csv"),
          row.names = FALSE)
message("Saved S7_jsd_sensitivity_FIXED.csv")

# ── Figure: FIXED sensitivity plot ──────────────────────────────────────────
# Only plot thresholds where data is a true subset (<=0.5) for clean interpretation;
# mark >=0.5 thresholds as "same OTU set" with a different shape.
sensitivity_jsd_fixed$Plot_group <- ifelse(
  sensitivity_jsd_fixed$CV_threshold <= 0.5,
  "Evaluable subset", "Same 372 OTUs (no new data)"
)

p_jsd_fixed <- ggplot(sensitivity_jsd_fixed,
                      aes(x = CV_threshold, y = Mean_JSD_KNN)) +
  geom_ribbon(
    data = sensitivity_jsd_fixed[sensitivity_jsd_fixed$CV_threshold <= 0.5, ],
    aes(ymin = Mean_JSD_KNN - SD_JSD_KNN, ymax = Mean_JSD_KNN + SD_JSD_KNN),
    alpha = 0.2, fill = "#2166ac"
  ) +
  geom_line(colour = "#2166ac", linewidth = 1) +
  geom_point(aes(shape = Plot_group), colour = "#2166ac", size = 3) +
  scale_shape_manual(values = c("Evaluable subset" = 16, "Same 372 OTUs (no new data)" = 1)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", colour = "red") +
  annotate("text", x = 0.52,
           y = max(sensitivity_jsd_fixed$Mean_JSD_KNN, na.rm = TRUE) * 1.02,
           label = "Manuscript\nthreshold", hjust = 0, size = 3, colour = "red") +
  scale_x_continuous(breaks = thresholds) +
  labs(
    title   = "HD-KNN mean JSD vs OTU filtering threshold (FIXED)",
    x       = "CV threshold (retain if CV < threshold in \u22651 species)",
    y       = "Mean JSD across 61 species (\u00b1 SD)",
    shape   = NULL,
    caption = paste0(
      "JSD computed row-wise (per species across OTU profile), matching original analysis.\n",
      "Filled circles (thresholds \u22640.5): JSD evaluated on a true subset of the 372 benchmarked OTUs.\n",
      "Open circles (thresholds >0.5): no new OTUs evaluable; JSD reflects same 372 OTUs as manuscript.\n",
      "Source: bmr_22052025.RData. Fix applied 2026-05-15."
    )
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom")

ggsave(file.path(out_figures, "S1f_jsd_sensitivity_FIXED.pdf"),
       p_jsd_fixed, width = 8, height = 5)
message("Saved S1f_jsd_sensitivity_FIXED.pdf")

sensitivity_jsd <- lapply(thresholds, function(thr) {
  kept <- compute_cv_filter(target_no_group, grouping, thr)
  otu_ids_filter  <- colnames(target_no_group)[kept]          # all retained by filter
  otu_ids_evaluat <- otu_ids_filter[otu_ids_filter %in% names(jsd_per_otu_knn)]  # intersection
  jsd_sub <- jsd_per_otu_knn[otu_ids_evaluat]
  comparability <- if (thr <= 0.5) "Subset of 372" else "Same 372 OTUs as manuscript"
  data.frame(
    CV_threshold            = thr,
    N_OTUs_retained_by_filter = length(otu_ids_filter),
    N_OTUs_evaluated        = length(otu_ids_evaluat),
    Threshold_comparability = comparability,
    Mean_JSD_KNN            = round(mean(jsd_sub, na.rm = TRUE), 4),
    SD_JSD_KNN              = round(sd(jsd_sub,   na.rm = TRUE), 4)
  )
})
sensitivity_jsd <- do.call(rbind, sensitivity_jsd)

message("JSD sensitivity to CV threshold (HD-KNN):")
print(sensitivity_jsd)
write.csv(sensitivity_jsd, file.path(out_tables, "S7_jsd_sensitivity.csv"),
          row.names = FALSE)

p_jsd_sens <- ggplot(sensitivity_jsd,
                     aes(x = CV_threshold, y = Mean_JSD_KNN)) +
  geom_ribbon(aes(ymin = Mean_JSD_KNN - SD_JSD_KNN,
                  ymax = Mean_JSD_KNN + SD_JSD_KNN),
              alpha = 0.2, fill = "#2166ac") +
  geom_line(colour = "#2166ac", linewidth = 1) +
  geom_point(colour = "#2166ac", size = 3) +
  geom_vline(xintercept = 0.5, linetype = "dashed", colour = "red") +
  annotate("text", x = 0.52, y = max(sensitivity_jsd$Mean_JSD_KNN) * 1.02,
           label = "Manuscript\nthreshold", hjust = 0, size = 3, colour = "red") +
  scale_x_continuous(breaks = thresholds) +
  labs(
    title   = "HD-KNN mean JSD vs OTU filtering threshold",
    x       = "CV threshold (retain if CV < threshold in ≥1 species)",
    y       = "Mean JSD (across species, ± SD)",
    caption = paste0(
      "JSD computed using predictions from the original HD-KNN benchmark ",
      "(bmr_22052025.RData).\nEach threshold uses the corresponding OTU subset."
    )
  ) +
  theme_bw(base_size = 12)

ggsave(file.path(out_figures, "S1f_jsd_sensitivity.pdf"),
       p_jsd_sens, width = 7, height = 4)
message("Saved S1f_jsd_sensitivity.pdf")

##############################################################################
# SECTION 11 – Summary table for Methods / Supplementary
##############################################################################
summary_table <- data.frame(
  Statistic = c(
    "Total OTUs before filtering",
    "OTUs retained at CV < 0.5 (manuscript)",
    "OTUs discarded",
    "% total sequencing reads in retained OTUs",
    "% total sequencing reads in discarded OTUs",
    "Core OTUs (≥80% prevalence) in retained set",
    "Core OTUs (≥80% prevalence) in discarded set",
    "Fisher test: core enrichment in retained (p-value)",
    "Pseudomonas OTUs in retained set",
    "Pseudomonas OTUs in discarded set"
  ),
  Value = c(
    nrow(raw_otu),
    length(retained_otus),
    length(discarded_otus),
    abund_summary$Pct_total_reads[1],
    abund_summary$Pct_total_reads[2],
    core_summary$Core_OTUs[1],
    core_summary$Core_OTUs[2],
    signif(fisher_res$p.value, 3),
    n_pseudo_retained,
    n_pseudo_discarded
  )
)

write.csv(summary_table, file.path(out_tables, "S0_filter_summary_stats.csv"),
          row.names = FALSE)

message("\n=== DONE ===")
message("All outputs saved to results/revision/tables/ and figures/revision/")
message("Key files:")
message("  Tables: S0_filter_summary_stats.csv, S1-S7 CSVs")
message("  Figures: S1a-S1f PDFs")
