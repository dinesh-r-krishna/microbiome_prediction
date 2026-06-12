##############################################################################
# revision_baseline_comparison.R
#
# Purpose:
#   Baseline and null model comparisons for the HD-KNN/GPR/SVR benchmark.
#   Implements: Global Mean, All-neighbour KNN, Family/group Mean,
#   Euclidean KNN (k=5), and Permuted HD-KNN null (100 permutations).
#
# Run after: required_packages.R, helper_functions.R, data_preparation.R
#
# Inputs:
#   results/bmr_22052025.RData
#
# Outputs:
#   results/revision/tables/R1_baseline_*.csv
#   figures/revision/Supplementary_Figure_S2.pdf, R1_baseline_*.pdf
#   results/revision/logs/R1_baseline_model_comparison_log.txt
#
# Note: This script was added during manuscript revision and does not
#       modify any original analysis scripts or results.
##############################################################################

library(tidyverse); library(philentropy); library(ggplot2); library(patchwork)

out_tables  <- "results/revision/tables/"
out_figures <- "figures/revision/"
out_logs    <- "results/revision/logs/"
dir.create(out_tables,  showWarnings = FALSE, recursive = TRUE)
dir.create(out_figures, showWarnings = FALSE, recursive = TRUE)
dir.create(out_logs,    showWarnings = FALSE, recursive = TRUE)


stopifnot(exists("X"), exists("Y"), exists("Brassica"), exists("Poaceae"))

n_species <- nrow(Y); n_otus <- ncol(Y); species <- rownames(Y)

# Define 4 mutually exclusive family groups (original Remaining includes Fabaceae)
family_group <- ifelse(species %in% Brassica, "Brassica",
                ifelse(species %in% Poaceae,  "Poaceae",
                ifelse(species %in% Fabaceae, "Fabaceae", "Other")))
names(family_group) <- species

log_lines <- c(paste("Run:", Sys.time()),
               sprintf("Species: %d, OTUs: %d", n_species, n_otus),
               sprintf("Groups: Brassica=%d, Poaceae=%d, Fabaceae=%d, Other=%d",
                       sum(family_group=="Brassica"), sum(family_group=="Poaceae"),
                       sum(family_group=="Fabaceae"), sum(family_group=="Other")))

message(paste(log_lines, collapse="\n"))

# ── JSD helper (row-wise, matching analysis_sec_4_2_comp.R) ──────────────
compute_jsd_per_species <- function(pred_mat, truth_mat) {
  sapply(seq_len(nrow(pred_mat)), function(s) {
    p <- pmax(unlist(pred_mat[s, ]), 0)
    q <- pmax(unlist(truth_mat[s, ]), 0)
    if (sum(p) == 0 || sum(q) == 0) return(NA_real_)
    tryCatch(
      philentropy::JSD(rbind(p, q), unit="log", est.prob="empirical", test.na=FALSE),
      error = function(e) NA_real_)
  })
}

##############################################################################
# BASELINE 1: Global Mean (LOO)
##############################################################################
message("=== Baseline 1: Global Mean ===")
pred_gmean <- matrix(NA, n_species, n_otus, dimnames=list(species, colnames(Y)))
for (s in seq_len(n_species)) pred_gmean[s,] <- colMeans(Y[-s,,drop=FALSE])
jsd_gmean <- compute_jsd_per_species(pred_gmean, Y); names(jsd_gmean) <- species

##############################################################################
# BASELINE 2: All-Neighbour KNN (k=N-1, LOO)
# Mathematically: mean of all 60 training profiles = Global Mean.
# We verify this numerically and report both for transparency.
##############################################################################
message("=== Baseline 2: All-Neighbour KNN (k=60) ===")
X_num <- as.matrix(sapply(X, as.numeric)); rownames(X_num) <- rownames(X)

pred_allnn <- matrix(NA, n_species, n_otus, dimnames=list(species, colnames(Y)))
for (s in seq_len(n_species)) {
  train_X <- X_num[-s,,drop=FALSE]; train_Y <- Y[-s,,drop=FALSE]
  dists <- apply(train_X, 1, function(tr) sum(tr != X_num[s,]) / length(tr))
  nn_idx <- order(dists)[1:(n_species-1)]  # all 60
  pred_allnn[s,] <- colMeans(train_Y[nn_idx,,drop=FALSE])
}
jsd_allnn <- compute_jsd_per_species(pred_allnn, Y); names(jsd_allnn) <- species

allnn_identical <- all(abs(pred_allnn - pred_gmean) < 1e-10)
message(sprintf("  All-Neighbour KNN == Global Mean? %s", allnn_identical))
log_lines <- c(log_lines, sprintf("All-Neighbour KNN identical to Global Mean: %s", allnn_identical))

##############################################################################
# BASELINE 3: Family Mean (LOO)
##############################################################################
message("=== Baseline 3: Family Mean ===")
pred_fam <- matrix(NA, n_species, n_otus, dimnames=list(species, colnames(Y)))
fam_used <- character(n_species); names(fam_used) <- species

for (s in seq_len(n_species)) {
  grp <- family_group[s]
  same_grp_idx <- which(family_group == grp & seq_len(n_species) != s)
  if (length(same_grp_idx) >= 1) {
    pred_fam[s,] <- colMeans(Y[same_grp_idx,,drop=FALSE])
    fam_used[s] <- grp
  } else {
    pred_fam[s,] <- colMeans(Y[-s,,drop=FALSE])
    fam_used[s] <- "Fallback (global mean)"
  }
}
jsd_fam <- compute_jsd_per_species(pred_fam, Y); names(jsd_fam) <- species

n_same_fam <- sum(fam_used != "Fallback (global mean)")
n_fallback <- sum(fam_used == "Fallback (global mean)")
message(sprintf("  Same-family prediction: %d species; Fallback: %d species", n_same_fam, n_fallback))

##############################################################################
# BASELINE 4: Euclidean KNN (k=5, LOO)
##############################################################################
message("=== Baseline 4: Euclidean KNN (k=5) ===")
k_eucl <- 5
pred_eucl <- matrix(NA, n_species, n_otus, dimnames=list(species, colnames(Y)))
for (s in seq_len(n_species)) {
  train_X <- X_num[-s,,drop=FALSE]; test_x <- X_num[s,,drop=FALSE]
  dists <- sqrt(rowSums(sweep(train_X, 2, test_x, "-")^2))
  nn_idx <- order(dists)[1:min(k_eucl, length(dists))]
  pred_eucl[s,] <- colMeans(Y[-s,,drop=FALSE][nn_idx,,drop=FALSE])
}
jsd_eucl <- compute_jsd_per_species(pred_eucl, Y); names(jsd_eucl) <- species

##############################################################################
# BASELINE 5: Permutation HD-KNN (k=5 fixed, not tuned, 100 permutations)
##############################################################################
message("=== Baseline 5: Permutation test (100 perms, k=5 fixed) ===")

hamming_knn_loo <- function(X_mat, Y_mat, k=5) {
  n <- nrow(X_mat); pred <- matrix(NA, n, ncol(Y_mat))
  for (s in seq_len(n)) {
    dists <- apply(X_mat[-s,,drop=FALSE], 1, function(tr) sum(tr != X_mat[s,])/length(tr))
    nn_idx <- order(dists)[1:min(k, length(dists))]
    pred[s,] <- colMeans(Y_mat[-s,,drop=FALSE][nn_idx,,drop=FALSE])
  }
  rownames(pred) <- rownames(X_mat); colnames(pred) <- colnames(Y_mat); pred
}

# Sanity: unpermuted HD-KNN k=5
pred_hd5 <- hamming_knn_loo(X_num, as.matrix(Y), k=5)
jsd_hd5  <- compute_jsd_per_species(pred_hd5, Y); names(jsd_hd5) <- species
message(sprintf("  HD-KNN k=5 (unpermuted sanity): mean JSD = %.4f", mean(jsd_hd5, na.rm=TRUE)))

set.seed(42); n_perm <- 100
perm_jsd_means <- numeric(n_perm)
for (p in seq_len(n_perm)) {
  if (p %% 25 == 0) message(sprintf("  perm %d/%d", p, n_perm))
  perm_idx <- sample(n_species)
  X_perm <- X_num[perm_idx,,drop=FALSE]; rownames(X_perm) <- species
  pred_perm <- hamming_knn_loo(X_perm, as.matrix(Y), k=5)
  perm_jsd_means[p] <- mean(compute_jsd_per_species(pred_perm, Y), na.rm=TRUE)
}
obs_jsd <- mean(jsd_hd5, na.rm=TRUE)
p_val <- mean(perm_jsd_means <= obs_jsd)
message(sprintf("  Permutation null: %.4f ± %.4f | Observed: %.4f | p=%.4f",
                mean(perm_jsd_means), sd(perm_jsd_means), obs_jsd, p_val))

##############################################################################
# SECTION 6: Extract original manuscript model JSD from bmr
##############################################################################
message("=== Loading manuscript model predictions ===")
if (!exists("bmr")) load("results/bmr_22052025.RData")

fix_cols <- function(resp_raw, truth_raw) {
  pred  <- as.data.frame(resp_raw[,-1]);  colnames(pred)  <- colnames(Y)
  truth <- as.data.frame(truth_raw[,-1]); colnames(truth) <- colnames(Y)
  rownames(pred) <- as.character(resp_raw$row_ids)
  rownames(truth) <- as.character(truth_raw$row_ids)
  list(pred=pred, truth=truth)
}
knn_fix <- fix_cols(extract_result_data(bmr,1,"response"), extract_result_data(bmr,1,"truth"))
gp_fix  <- fix_cols(extract_result_data(bmr,2,"response"), extract_result_data(bmr,2,"truth"))
svm_fix <- fix_cols(extract_result_data(bmr,3,"response"), extract_result_data(bmr,3,"truth"))

jsd_knn <- compute_jsd_per_species(knn_fix$pred, knn_fix$truth); names(jsd_knn) <- species
jsd_gp  <- compute_jsd_per_species(gp_fix$pred,  gp_fix$truth);  names(jsd_gp)  <- species
jsd_svm <- compute_jsd_per_species(svm_fix$pred, svm_fix$truth);  names(jsd_svm) <- species

message(sprintf("  HD-KNN (bmr tuned): %.4f ± %.4f", mean(jsd_knn,na.rm=T), sd(jsd_knn,na.rm=T)))
message(sprintf("  HD-GPR (bmr tuned): %.4f ± %.4f", mean(jsd_gp,na.rm=T),  sd(jsd_gp,na.rm=T)))
message(sprintf("  HD-SVR (bmr tuned): %.4f ± %.4f", mean(jsd_svm,na.rm=T), sd(jsd_svm,na.rm=T)))

##############################################################################
# SECTION 7: Summary table
##############################################################################
all_models <- list(
  list(name="Global Mean (LOO)",           jsd=jsd_gmean, type="Baseline",
       note="Predicts column-wise mean of 60 training species"),
  list(name="All-Neighbour KNN (k=60)",    jsd=jsd_allnn, type="Baseline",
       note=sprintf("HD-KNN with k=N-1; identical to Global Mean: %s", allnn_identical)),
  list(name="Family Mean (LOO)",           jsd=jsd_fam,   type="Baseline",
       note=sprintf("Same-family mean; %d same-family, %d fallback", n_same_fam, n_fallback)),
  list(name="Euclidean KNN (k=5)",         jsd=jsd_eucl,  type="Baseline",
       note="Euclidean distance on raw ITS features; k=5 fixed"),
  list(name="HD-KNN (k=5, fixed)",         jsd=jsd_hd5,   type="Sanity check",
       note="Unpermuted HD-KNN k=5, no tuning; validates our LOO implementation"),
  list(name="Permuted HD-KNN (null, k=5)", jsd=rep(mean(perm_jsd_means),n_species), type="Null",
       note=sprintf("Mean of 100 perms; p=%.4f; k=5 fixed, not tuned", p_val)),
  list(name="HD-KNN (tuned, manuscript)",  jsd=jsd_knn,   type="Manuscript",
       note="From bmr_22052025.RData; nested CV tuned k"),
  list(name="HD-GPR (tuned, manuscript)",  jsd=jsd_gp,    type="Manuscript",
       note="From bmr_22052025.RData; Hamming-kernel GP"),
  list(name="HD-SVR (tuned, manuscript)",  jsd=jsd_svm,   type="Manuscript",
       note="From bmr_22052025.RData; Hamming-kernel SVM")
)

summary_df <- do.call(rbind, lapply(all_models, function(m) {
  data.frame(Model=m$name, Type=m$type,
             Mean_JSD=round(mean(m$jsd,na.rm=T),4),
             SD_JSD=round(sd(m$jsd,na.rm=T),4),
             N_species=sum(!is.na(m$jsd)),
             Note=m$note, stringsAsFactors=FALSE)
}))
write.csv(summary_df, file.path(out_tables,"R1_baseline_model_comparison.csv"), row.names=FALSE)
message("Saved R1_baseline_model_comparison.csv")

##############################################################################
# SECTION 8: Per-species table
##############################################################################
ps_df <- data.frame(
  Species=species, Family_group=family_group, Family_pred_type=fam_used,
  JSD_GlobalMean=round(jsd_gmean,4), JSD_FamilyMean=round(jsd_fam,4),
  JSD_EuclKNN=round(jsd_eucl,4), JSD_HDKNN_k5=round(jsd_hd5,4),
  JSD_HDKNN_bmr=round(jsd_knn,4), JSD_HDGPR_bmr=round(jsd_gp,4),
  JSD_HDSVR_bmr=round(jsd_svm,4),
  Improv_KNN_vs_GlobalMean=round(jsd_gmean-jsd_knn,4),
  Improv_KNN_vs_FamilyMean=round(jsd_fam-jsd_knn,4),
  Improv_KNN_vs_EuclKNN=round(jsd_eucl-jsd_knn,4),
  stringsAsFactors=FALSE)
write.csv(ps_df, file.path(out_tables,"R1_baseline_per_species.csv"), row.names=FALSE)

##############################################################################
# SECTION 9: Statistical tests
##############################################################################
run_paired_test <- function(model_jsd, base_jsd, model_name, base_name) {
  w <- wilcox.test(model_jsd, base_jsd, paired=TRUE, alternative="less")
  n_wins <- sum(model_jsd < base_jsd, na.rm=TRUE)
  data.frame(Model=model_name, Baseline=base_name,
             Model_mean_JSD=round(mean(model_jsd,na.rm=T),4),
             Baseline_mean_JSD=round(mean(base_jsd,na.rm=T),4),
             Delta_JSD=round(mean(base_jsd,na.rm=T)-mean(model_jsd,na.rm=T),4),
             N_model_wins=n_wins, N_species=length(model_jsd),
             Pct_wins=round(100*n_wins/length(model_jsd),1),
             Wilcoxon_p=signif(w$p.value,4),
             stringsAsFactors=FALSE)
}

tests <- rbind(
  run_paired_test(jsd_knn, jsd_gmean, "HD-KNN (tuned)","Global Mean"),
  run_paired_test(jsd_knn, jsd_fam,   "HD-KNN (tuned)","Family Mean"),
  run_paired_test(jsd_knn, jsd_eucl,  "HD-KNN (tuned)","Euclidean KNN (k=5)"),
  run_paired_test(jsd_gp,  jsd_gmean, "HD-GPR (tuned)","Global Mean"),
  run_paired_test(jsd_gp,  jsd_fam,   "HD-GPR (tuned)","Family Mean"),
  run_paired_test(jsd_svm, jsd_gmean, "HD-SVR (tuned)","Global Mean"),
  run_paired_test(jsd_svm, jsd_fam,   "HD-SVR (tuned)","Family Mean")
)
# Add permutation row
tests <- rbind(tests, data.frame(
  Model="HD-KNN (k=5 fixed)", Baseline="Permuted HD-KNN (100 perms)",
  Model_mean_JSD=round(obs_jsd,4), Baseline_mean_JSD=round(mean(perm_jsd_means),4),
  Delta_JSD=round(mean(perm_jsd_means)-obs_jsd,4),
  N_model_wins=sum(perm_jsd_means > obs_jsd), N_species=n_perm,
  Pct_wins=round(100*mean(perm_jsd_means > obs_jsd),1),
  Wilcoxon_p=p_val, stringsAsFactors=FALSE))

write.csv(tests, file.path(out_tables,"R1_baseline_statistical_tests.csv"), row.names=FALSE)

##############################################################################
# SECTION 10: Figures
##############################################################################

# ── B1: Bar chart ─────────────────────────────────────────────────────────
bar_names <- c("Global\nMean","Family/group\nMean","Euclidean\nKNN","HD-KNN\n(tuned)","HD-GPR\n(tuned)","HD-SVR\n(tuned)")
bar_df <- data.frame(
  Model=factor(bar_names, levels=bar_names),
  Mean_JSD=c(mean(jsd_gmean,na.rm=T), mean(jsd_fam,na.rm=T), mean(jsd_eucl,na.rm=T),
             mean(jsd_knn,na.rm=T), mean(jsd_gp,na.rm=T), mean(jsd_svm,na.rm=T)),
  SD_JSD=c(sd(jsd_gmean,na.rm=T), sd(jsd_fam,na.rm=T), sd(jsd_eucl,na.rm=T),
           sd(jsd_knn,na.rm=T), sd(jsd_gp,na.rm=T), sd(jsd_svm,na.rm=T)),
  Type=c("Baseline/null models","Baseline/null models","Baseline/null models","Proposed HD models","Proposed HD models","Proposed HD models"))

p_bar <- ggplot(bar_df, aes(x=Model, y=Mean_JSD, fill=Type)) +
  geom_col(width=0.6) +
  geom_errorbar(aes(ymin=Mean_JSD-SD_JSD, ymax=Mean_JSD+SD_JSD), width=0.2) +
  scale_fill_manual(values=c("Baseline/null models"="#d6604d","Proposed HD models"="#4393c3")) +
  labs(title="Baseline and proposed HD models: mean JSD",
       y="Mean JSD across 61 species (± SD)", x=NULL, fill=NULL,
       caption="JSD computed per species across the 372-OTU profile. All models were evaluated using the same 61-species × 372-OTU target matrix and leave-one-species-out protocol.") +
  theme_bw(base_size=12) + theme(legend.position="bottom")
ggsave(file.path(out_figures,"Supplementary_Figure_S2.pdf"), p_bar, width=8, height=5)

# ── B2: Per-species dot plot (Global Mean vs Family Mean vs HD-KNN) ──────
dot_df <- ps_df %>%
  select(Species, Family_group, JSD_GlobalMean, JSD_FamilyMean, JSD_HDKNN_bmr) %>%
  pivot_longer(starts_with("JSD_"), names_to="Model", values_to="JSD") %>%
  mutate(Model=recode(Model, JSD_GlobalMean="Global Mean",
                      JSD_FamilyMean="Family Mean", JSD_HDKNN_bmr="HD-KNN (tuned)"),
         Species=factor(Species, levels=rev(ps_df$Species[order(ps_df$JSD_GlobalMean)])))

p_dot <- ggplot(dot_df, aes(x=JSD, y=Species, colour=Model, shape=Model)) +
  geom_point(size=2, alpha=0.8) +
  scale_colour_manual(values=c("Global Mean"="#d6604d","Family Mean"="#f4a582","HD-KNN (tuned)"="#2166ac")) +
  facet_wrap(~Family_group, scales="free_y", ncol=2) +
  labs(title="Per-species JSD: Baselines vs HD-KNN (tuned)", x="JSD (lower = better)",
       y=NULL, caption="Species ordered by Global Mean JSD. Faceted by family group.") +
  theme_bw(base_size=10) + theme(legend.position="bottom", axis.text.y=element_text(size=6))
ggsave(file.path(out_figures,"R1_baseline_per_species_JSD.pdf"), p_dot, width=10, height=10)

# ── B3: Permutation histogram ────────────────────────────────────────────
perm_df <- data.frame(Permutation=1:n_perm, Mean_JSD=perm_jsd_means)
p_perm <- ggplot(perm_df, aes(x=Mean_JSD)) +
  geom_histogram(bins=30, fill="#d6604d", alpha=0.7, colour="white") +
  geom_vline(xintercept=obs_jsd, colour="#2166ac", linewidth=1) +
  annotate("text", x=obs_jsd-0.003, y=Inf, vjust=2, hjust=1,
           label=sprintf("Observed\nJSD=%.4f", obs_jsd), colour="#2166ac", size=3.5) +
  labs(title="Permutation Test: Is Host Relatedness Signal Real?",
       subtitle=sprintf("p = %.4f (%d/%d permutations ≤ observed)", p_val, sum(perm_jsd_means<=obs_jsd), n_perm),
       x="Mean JSD (100 random permutations of species labels)", y="Count",
       caption="HD-KNN k=5 (fixed, not tuned). Permutation shuffles species-feature mapping.") +
  theme_bw(base_size=12)
ggsave(file.path(out_figures,"R1_baseline_permutation_histogram.pdf"), p_perm, width=7, height=5)

# Save permutation distribution
write.csv(perm_df, file.path(out_tables,"R1_permutation_jsd_distribution.csv"), row.names=FALSE)

##############################################################################
# SECTION 11: Log file
##############################################################################
log_lines <- c(log_lines, "",
  "=== RESULTS ===",
  sprintf("Global Mean:       %.4f ± %.4f", mean(jsd_gmean,na.rm=T), sd(jsd_gmean,na.rm=T)),
  sprintf("All-Neighbour KNN: %.4f ± %.4f (identical to Global Mean: %s)",
          mean(jsd_allnn,na.rm=T), sd(jsd_allnn,na.rm=T), allnn_identical),
  sprintf("Family Mean:       %.4f ± %.4f (%d same-family, %d fallback)",
          mean(jsd_fam,na.rm=T), sd(jsd_fam,na.rm=T), n_same_fam, n_fallback),
  sprintf("Euclidean KNN k=5: %.4f ± %.4f", mean(jsd_eucl,na.rm=T), sd(jsd_eucl,na.rm=T)),
  sprintf("HD-KNN k=5 fixed:  %.4f ± %.4f (sanity check)", mean(jsd_hd5,na.rm=T), sd(jsd_hd5,na.rm=T)),
  sprintf("Permuted null:     %.4f ± %.4f (p=%.4f)", mean(perm_jsd_means), sd(perm_jsd_means), p_val),
  sprintf("HD-KNN (bmr):      %.4f ± %.4f", mean(jsd_knn,na.rm=T), sd(jsd_knn,na.rm=T)),
  sprintf("HD-GPR (bmr):      %.4f ± %.4f", mean(jsd_gp,na.rm=T),  sd(jsd_gp,na.rm=T)),
  sprintf("HD-SVR (bmr):      %.4f ± %.4f", mean(jsd_svm,na.rm=T), sd(jsd_svm,na.rm=T)),
  "", "=== STATISTICAL TESTS ===")

for (i in seq_len(nrow(tests))) {
  log_lines <- c(log_lines, sprintf("%s vs %s: delta=%.4f, wins=%d/%d (%.1f%%), p=%.4g",
    tests$Model[i], tests$Baseline[i], tests$Delta_JSD[i],
    tests$N_model_wins[i], tests$N_species[i], tests$Pct_wins[i], tests$Wilcoxon_p[i]))
}
writeLines(log_lines, file.path(out_logs, "R1_baseline_model_comparison_log.txt"))

message("\n=== DONE ===")
print(summary_df[,1:4])
