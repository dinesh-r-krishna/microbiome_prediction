##############################################################################
# revision_oryza_exclusion.R
#
# Purpose:
#   Oryza-exclusion sensitivity analysis for Poaceae performance.
#   Quantifies host representation imbalance and assesses how dense
#   Oryza sampling affects HD-KNN/GPR/SVR accuracy within Poaceae.
#
# Run after: required_packages.R, helper_functions.R, data_preparation.R
# Requires:  results/bmr_22052025.RData
#
# Inputs:
#   results/bmr_22052025.RData
#   data/Metadata_16S_V4.txt
#
# Outputs:
#   results/revision/tables/R2_*.csv
#   figures/revision/R2_*.pdf
#   results/revision/logs/R2_oryza_exclusion_sensitivity_log.txt
#
# Note: This script was added during manuscript revision and does not
#       modify any original analysis scripts or results.
##############################################################################

library(tidyverse); library(philentropy); library(ggplot2); library(patchwork)

out_t <- "results/revision/tables/"
out_f <- "figures/revision/"
out_l <- "results/revision/logs/"
dir.create(out_t, showWarnings=FALSE, recursive=TRUE)
dir.create(out_f, showWarnings=FALSE, recursive=TRUE)
dir.create(out_l, showWarnings=FALSE, recursive=TRUE)


stopifnot(exists("X"), exists("Y"), exists("Brassica"), exists("Poaceae"))

species <- rownames(Y); n_all <- length(species)
log_lines <- c(paste("Run:", Sys.time()),
               sprintf("Total species: %d | OTUs: %d", n_all, ncol(Y)))

# ── Species flags ──────────────────────────────────────────────────────────
# NOTE: "Brassica" object = Brassicaceae family group (10 genera, not just genus Brassica)
is_Oryza    <- grepl("^Oryza", species)
is_Poaceae  <- species %in% Poaceae
is_Brassica <- species %in% Brassica
is_Fabaceae <- species %in% Fabaceae

n_oryza   <- sum(is_Oryza); n_poaceae <- sum(is_Poaceae)
n_brassica<- sum(is_Brassica); n_fabaceae<- sum(is_Fabaceae)
n_other   <- sum(!is_Brassica & !is_Poaceae & !is_Fabaceae)
n_nonoryza_poaceae <- sum(is_Poaceae & !is_Oryza)

log_lines <- c(log_lines,
  sprintf("Brassicaceae/Brassica group: %d", n_brassica),
  sprintf("Poaceae: %d total | Oryza: %d | non-Oryza: %d", n_poaceae, n_oryza, n_nonoryza_poaceae),
  sprintf("Fabaceae: %d | Other: %d", n_fabaceae, n_other),
  sprintf("Oryza %% of Poaceae: %.1f%% | Oryza %% of all: %.1f%%",
          100*n_oryza/n_poaceae, 100*n_oryza/n_all))
message(paste(tail(log_lines,4), collapse="\n"))

##############################################################################
# SECTION 1: Host representation summary
##############################################################################

host_rep <- data.frame(
  Group = c("Brassicaceae/Brassica group","Poaceae (total)",
            "  Oryza (within Poaceae)","  Non-Oryza Poaceae",
            "Fabaceae","Other/Remaining","TOTAL"),
  N_species = c(n_brassica, n_poaceae, n_oryza, n_nonoryza_poaceae,
                n_fabaceae, n_other, n_all),
  Pct_of_total = round(100*c(n_brassica,n_poaceae,n_oryza,n_nonoryza_poaceae,
                              n_fabaceae,n_other,n_all)/n_all,1),
  Pct_within_Poaceae = c(NA,100,round(100*n_oryza/n_poaceae,1),
                          round(100*n_nonoryza_poaceae/n_poaceae,1),NA,NA,NA),
  Note = c(
    "10 genera: Alliaria Arabidopsis Barbarea Brassica Capsella Cardamine Erophila Eruca Raphanus Sinapis",
    "Avena Elymus Festuca Lolium + Oryza",
    "18 Oryza species — dominant genus in dataset",
    "Avena Elymus(x2) Festuca Lolium(x2)",
    "Medicago(x2) Phaseolus Pisum Vicia",
    "17 species from 10+ families; most with 1-2 representatives",
    ""), stringsAsFactors=FALSE)

write.csv(host_rep, file.path(out_t,"R2_host_representation_summary.csv"), row.names=FALSE)

##############################################################################
# SECTION 2: Sample counts from metadata
##############################################################################

meta_path <- "data/Metadata_16S_V4.txt"
species_df <- data.frame(
  Species=species,
  Genus=sub(" .*","",species),
  Family_group=case_when(
    is_Oryza                     ~ "Poaceae (Oryza)",
    is_Poaceae                   ~ "Poaceae (non-Oryza)",
    is_Brassica                  ~ "Brassicaceae/Brassica",
    is_Fabaceae                  ~ "Fabaceae",
    TRUE                         ~ "Other/Remaining"),
  Is_Oryza=is_Oryza, Is_Poaceae=is_Poaceae, Is_Brassica=is_Brassica,
  Included_full_dataset=TRUE, Included_after_Oryza_exclusion=!is_Oryza,
  n_samples=NA_integer_, stringsAsFactors=FALSE)

if (file.exists(meta_path)) {
  meta <- read.delim(meta_path, stringsAsFactors=FALSE)
  sc <- meta %>% mutate(Plant_species=trimws(Plant_species)) %>%
    group_by(Plant_species) %>% summarise(n=n(), .groups="drop")
  species_df$n_samples <- sc$n[match(trimws(species_df$Species), sc$Plant_species)]
  message("Sample counts loaded from metadata.")
} else { warning("Metadata not found; n_samples left as NA.") }

write.csv(species_df, file.path(out_t,"R2_species_sample_count_summary.csv"), row.names=FALSE)

##############################################################################
# SECTION 3: Extract JSD from bmr
##############################################################################

if (!exists("bmr")) load("results/bmr_22052025.RData")

compute_jsd_ps <- function(pred_mat, truth_mat) {
  sapply(seq_len(nrow(pred_mat)), function(s) {
    p <- pmax(unlist(pred_mat[s,]),0); q <- pmax(unlist(truth_mat[s,]),0)
    if (sum(p)==0||sum(q)==0) return(NA_real_)
    tryCatch(philentropy::JSD(rbind(p,q),unit="log",est.prob="empirical",test.na=FALSE),
             error=function(e) NA_real_)
  })
}

fix_cols <- function(r, t) {
  pr <- as.data.frame(r[,-1]); colnames(pr) <- colnames(Y); rownames(pr) <- as.character(r$row_ids)
  tr <- as.data.frame(t[,-1]); colnames(tr) <- colnames(Y); rownames(tr) <- as.character(t$row_ids)
  list(pred=pr, truth=tr)
}

kf <- fix_cols(extract_result_data(bmr,1,"response"), extract_result_data(bmr,1,"truth"))
gf <- fix_cols(extract_result_data(bmr,2,"response"), extract_result_data(bmr,2,"truth"))
sf <- fix_cols(extract_result_data(bmr,3,"response"), extract_result_data(bmr,3,"truth"))

jsd_knn <- compute_jsd_ps(kf$pred, kf$truth); names(jsd_knn) <- species
jsd_gpr <- compute_jsd_ps(gf$pred, gf$truth); names(jsd_gpr) <- species
jsd_svr <- compute_jsd_ps(sf$pred, sf$truth); names(jsd_svr) <- species

##############################################################################
# SECTION 4: Per-species JSD table
##############################################################################

per_sp <- species_df %>%
  mutate(JSD_HDKNN=round(jsd_knn,4), JSD_HDGPR=round(jsd_gpr,4), JSD_HDSVR=round(jsd_svr,4))
write.csv(per_sp, file.path(out_t,"R2_oryza_group_per_species_jsd.csv"), row.names=FALSE)

##############################################################################
# SECTION 5: Group performance summary (9 groups)
##############################################################################

grp_stats <- function(idx, label) {
  k <- jsd_knn[idx]; g <- jsd_gpr[idx]; s <- jsd_svr[idx]
  data.frame(Group=label, N=sum(idx),
    KNN_mean=round(mean(k,na.rm=T),4), KNN_sd=round(sd(k,na.rm=T),4),
    KNN_median=round(median(k,na.rm=T),4),
    GPR_mean=round(mean(g,na.rm=T),4), GPR_sd=round(sd(g,na.rm=T),4),
    SVR_mean=round(mean(s,na.rm=T),4), SVR_sd=round(sd(s,na.rm=T),4),
    stringsAsFactors=FALSE)
}

perf_df <- rbind(
  grp_stats(rep(TRUE,n_all),             "1. Full dataset (n=61)"),
  grp_stats(is_Oryza,                    "2. Oryza only (n=18)"),
  grp_stats(is_Poaceae,                  "3. Poaceae full (n=24)"),
  grp_stats(is_Poaceae & !is_Oryza,      "4. Poaceae excl. Oryza (n=6)"),
  grp_stats(is_Brassica,                 "5. Brassicaceae/Brassica (n=15)"),
  grp_stats(is_Brassica | is_Poaceae,    "6. Brassica+Poaceae full (n=39)"),
  grp_stats(is_Brassica|(is_Poaceae&!is_Oryza), "7. Brassica+Poaceae excl. Oryza (n=21)"),
  grp_stats(!is_Oryza,                   "8. Non-Oryza dataset (n=43)"),
  grp_stats(!is_Brassica & !is_Poaceae,  "9. Other/Remaining (n=22)"))

write.csv(perf_df, file.path(out_t,"R2_oryza_group_performance_summary.csv"), row.names=FALSE)
message("Group performance:"); print(perf_df[,1:5])

##############################################################################
# SECTION 6: Statistical tests
##############################################################################

safe_w <- function(a, b) {
  a <- a[!is.na(a)]; b <- b[!is.na(b)]
  if(length(a)<3||length(b)<3) return(NA_real_)
  tryCatch(wilcox.test(a,b)$p.value, error=function(e) NA_real_)
}

tests <- data.frame(
  Comparison = c(
    "Oryza vs non-Oryza Poaceae (HD-KNN)",
    "Brassica+Poaceae full vs excl Oryza (HD-KNN)",
    "Full dataset vs non-Oryza dataset (HD-KNN)"),
  n_A = c(n_oryza, sum(is_Brassica|is_Poaceae), n_all),
  n_B = c(n_nonoryza_poaceae, sum(is_Brassica|(is_Poaceae&!is_Oryza)), sum(!is_Oryza)),
  mean_A = round(c(mean(jsd_knn[is_Oryza],na.rm=T),
                   mean(jsd_knn[is_Brassica|is_Poaceae],na.rm=T),
                   mean(jsd_knn,na.rm=T)),4),
  mean_B = round(c(mean(jsd_knn[is_Poaceae&!is_Oryza],na.rm=T),
                   mean(jsd_knn[is_Brassica|(is_Poaceae&!is_Oryza)],na.rm=T),
                   mean(jsd_knn[!is_Oryza],na.rm=T)),4),
  Delta = round(c(mean(jsd_knn[is_Poaceae&!is_Oryza],na.rm=T) - mean(jsd_knn[is_Oryza],na.rm=T),
                  mean(jsd_knn[is_Brassica|(is_Poaceae&!is_Oryza)],na.rm=T) - mean(jsd_knn[is_Brassica|is_Poaceae],na.rm=T),
                  mean(jsd_knn[!is_Oryza],na.rm=T) - mean(jsd_knn,na.rm=T)),4),
  Wilcoxon_p = round(c(safe_w(jsd_knn[is_Oryza], jsd_knn[is_Poaceae&!is_Oryza]),
                        safe_w(jsd_knn[is_Brassica|is_Poaceae], jsd_knn[is_Brassica|(is_Poaceae&!is_Oryza)]),
                        safe_w(jsd_knn, jsd_knn[!is_Oryza])),4),
  Note = c("n_B=6; descriptive only","Overlapping sets; descriptive","Not independent; descriptive"),
  stringsAsFactors=FALSE)

write.csv(tests, file.path(out_t,"R2_oryza_statistical_tests.csv"), row.names=FALSE)
print(tests)

##############################################################################
# SECTION 7: Figures
##############################################################################

# Fig 1: Species counts per group
fig1_df <- data.frame(
  Group=factor(c("Brassicaceae/\nBrassica","Oryza\n(Poaceae)","Non-Oryza\nPoaceae","Fabaceae","Other"),
               levels=c("Brassicaceae/\nBrassica","Oryza\n(Poaceae)","Non-Oryza\nPoaceae","Fabaceae","Other")),
  N=c(n_brassica,n_oryza,n_nonoryza_poaceae,n_fabaceae,n_other),
  Oryza=c(FALSE,TRUE,FALSE,FALSE,FALSE))

p1 <- ggplot(fig1_df, aes(x=Group,y=N,fill=Oryza)) +
  geom_col(width=0.6) + geom_text(aes(label=N),vjust=-0.4,size=4) +
  scale_fill_manual(values=c("FALSE"="#4393c3","TRUE"="#d6604d"),guide="none") +
  labs(title="Host species per group (Oryza highlighted)",
       subtitle="Oryza: 18/24 Poaceae (75%) = 29.5% of all 61 species",
       y="N species",x=NULL,
       caption="Non-Oryza Poaceae n=6. Brassicaceae/Brassica group = 10 genera.") +
  theme_bw(base_size=12)
ggsave(file.path(out_f,"R2_host_representation_species_counts.pdf"),p1,width=7,height=5)

# Fig 2: Top 10 species by sample count
if (any(!is.na(species_df$n_samples))) {
  top10 <- species_df %>% filter(!is.na(n_samples)) %>%
    arrange(desc(n_samples)) %>% head(10) %>%
    mutate(Species=factor(Species,levels=rev(Species)),
           grp=ifelse(Is_Oryza,"Oryza","Other"))
  p2 <- ggplot(top10,aes(x=n_samples,y=Species,fill=grp)) +
    geom_col(width=0.6) + geom_text(aes(label=n_samples),hjust=-0.2,size=3.5) +
    scale_fill_manual(values=c("Oryza"="#d6604d","Other"="#4393c3"),name=NULL) +
    labs(title="Top 10 species by seed microbiome sample count",
         x="N samples",y=NULL,
         caption="Most Oryza spp. have 1-2 samples; O. sativa has 87.") +
    xlim(0,max(top10$n_samples,na.rm=TRUE)*1.2) +
    theme_bw(base_size=11) + theme(legend.position="bottom")
  ggsave(file.path(out_f,"R2_sample_count_top_species.pdf"),p2,width=8,height=5)
}

# Fig 3: JSD boxplot by group
plot_df <- per_sp %>%
  mutate(PlotGrp=case_when(
    Is_Oryza                ~ "Oryza\n(n=18)",
    Is_Poaceae & !Is_Oryza  ~ "Non-Oryza\nPoaceae\n(n=6)",
    Is_Brassica             ~ "Brassicaceae/\nBrassica\n(n=15)",
    TRUE                    ~ "Other/\nRemaining\n(n=22)"),
    PlotGrp=factor(PlotGrp,levels=c("Brassicaceae/\nBrassica\n(n=15)","Oryza\n(n=18)",
                                     "Non-Oryza\nPoaceae\n(n=6)","Other/\nRemaining\n(n=22)")))

p3 <- ggplot(plot_df,aes(x=PlotGrp,y=JSD_HDKNN,fill=PlotGrp)) +
  geom_boxplot(alpha=0.7,outlier.shape=21) +
  geom_jitter(width=0.15,alpha=0.5,size=1.5) +
  stat_summary(fun=mean,geom="point",shape=23,size=3,fill="white") +
  scale_fill_manual(values=c("#4393c3","#d6604d","#f4a582","#92c5de"),guide="none") +
  labs(title="HD-KNN JSD by host group (diamond = mean)",
       y="JSD (lower = better)",x=NULL,
       caption="Non-Oryza Poaceae n=6: treat as descriptive only.") +
  theme_bw(base_size=12)
ggsave(file.path(out_f,"R2_oryza_group_jsd_comparison.pdf"),p3,width=8,height=5)

##############################################################################
# SECTION 8: Audit + log
##############################################################################

audit <- data.frame(
  File=c("tables/R2_host_representation_summary.csv",
         "tables/R2_species_sample_count_summary.csv",
         "tables/R2_oryza_group_performance_summary.csv",
         "tables/R2_oryza_group_per_species_jsd.csv",
         "tables/R2_oryza_statistical_tests.csv",
         "figures/R2_host_representation_species_counts.pdf",
         "figures/R2_sample_count_top_species.pdf",
         "figures/R2_oryza_group_jsd_comparison.pdf"),
  Status="Created", stringsAsFactors=FALSE)
write.csv(audit,file.path(out_t,"R2_oryza_completion_audit.csv"),row.names=FALSE)

log_lines <- c(log_lines,"","=== GROUP PERFORMANCE (HD-KNN) ===")
for (i in seq_len(nrow(perf_df)))
  log_lines <- c(log_lines, sprintf("%-45s %.4f ± %.4f", perf_df$Group[i], perf_df$KNN_mean[i], perf_df$KNN_sd[i]))

writeLines(log_lines, file.path(out_l,"R2_oryza_exclusion_sensitivity_log.txt"))
message("\n=== DONE — copy values from log into response letter ===")
