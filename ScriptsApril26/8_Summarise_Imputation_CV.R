#######################################################################################################################
#*****  8: Summarise the K-fold masking cross-validation of imputation (simulated + real data)  *****
#######################################################################################################################
# Reads the summary files written by 3b_Imputation_CV_simData.R / 3b_Imputation_CV_realData.R:
#   SimRep<r>/Outputs/ImputationCV/3b_ImputationCV_<GE>_<Array>_<Ped>.RData
#   Real_data/Outputs/ImputationCV/3b_ImputationCV_<Ped>.RData
# and writes to <workingDir>/Outputs_ImputationCV/:
#   ImputationCV_perFold.csv        one row per dataset x replicate x condition x fold
#   ImputationCV_perRep.csv         pooled over the folds of one CV run, plus mean / SD over its folds
#   ImputationCV_summary.csv        simulation: mean / SD over replicates; real data: pooled, SD over folds
#   ImputationCV_vsNoPed.csv        paired differences to "no pedigree" (same masked cells)
#   ImputationCV_byMAF.csv, ImputationCV_byRole.csv
#   ImputationCV_DR2_calibration.csv   Beagle's DR2 against the empirical (CV) dosage r2 per marker
#   ImputationCV_Accuracy.png, ImputationCV_byMAF.png, ImputationCV_DR2_calibration.png
#
# Usage: Rscript 8_Summarise_Imputation_CV.R <workingDir> [nRep = 10]
#######################################################################################################################
rm(list = ls())
suppressMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
workingDir <- args[1]
nRep <- if (length(args) > 1) as.integer(args[2]) else 10
outDir <- file.path(workingDir, "Outputs_ImputationCV")
dir.create(outDir, showWarnings = FALSE)

#---- Collect ----
files <- c(unlist(lapply(seq_len(nRep), function(r)
             list.files(file.path(workingDir, paste0("SimRep", r), "Outputs", "ImputationCV"),
                        pattern = "^3b_ImputationCV_.*\\.RData$", full.names = TRUE))),
           list.files(file.path(workingDir, "Real_data", "Outputs", "ImputationCV"),
                      pattern = "^3b_ImputationCV_.*\\.RData$", full.names = TRUE))
files <- files[!grepl("_cv\\.RData$", files)]
if (length(files) == 0) stop("No 3b_ImputationCV_*.RData files found under ", workingDir)
message("Reading ", length(files), " CV runs")

grab <- function(slot) bind_rows(lapply(files, function(f) {
  e <- new.env(); load(f, envir = e)
  cbind(e$cond, as.data.frame(e$summ[[slot]]))
}))
per_fold   <- grab("per_fold")
pooled     <- grab("pooled")
per_maf    <- grab("per_fold_maf")
per_role   <- grab("per_fold_role")
per_marker <- grab("per_marker")
inputs     <- grab("input")

keys <- c("Dataset", "Rep", "GE", "Array", "Pedigree")
write.csv(per_fold, file.path(outDir, "ImputationCV_perFold.csv"), row.names = FALSE)

#---- Per CV run: pooled over folds + spread over folds ----
fold_spread <- per_fold %>%
  group_by(across(all_of(keys))) %>%
  summarise(n_folds = n(),
            across(c(conc, conc_het, r2_ds), list(fold_mean = mean, fold_sd = sd)), .groups = "drop")
per_rep <- pooled %>%
  left_join(fold_spread, by = keys) %>%
  left_join(inputs %>% select(all_of(keys), n_markers, n_samples, missing_in_input, beagle_min_total), by = keys)
write.csv(per_rep, file.path(outDir, "ImputationCV_perRep.csv"), row.names = FALSE)

#---- Summary per condition ----
metrics <- intersect(c("conc", "conc_het", "conc_hom_minor", "conc_hom_major", "r2_gt", "r2_ds",
                       "conc_truth", "r2_ds_truth", "input_err_imputed_true"), names(per_rep))
sim_summary <- per_rep %>%
  filter(Dataset == "Simulated") %>%
  group_by(Dataset, GE, Array, Pedigree) %>%
  summarise(n_reps = n(), n_input_err = sum(n_input_err),
            across(all_of(metrics), list(mean = ~ mean(.x, na.rm = TRUE), sd = ~ sd(.x, na.rm = TRUE))),
            .groups = "drop")
# Real data: one CV run per pedigree, so the SD is the SD over folds
real_summary <- per_rep %>%
  filter(Dataset == "Real") %>%
  transmute(Dataset, GE, Array, Pedigree, n_reps = 1L,
            conc_mean = conc, conc_sd = conc_fold_sd, conc_het_mean = conc_het, conc_het_sd = conc_het_fold_sd,
            conc_hom_minor_mean = conc_hom_minor, conc_hom_major_mean = conc_hom_major,
            r2_gt_mean = r2_gt, r2_ds_mean = r2_ds, r2_ds_sd = r2_ds_fold_sd)
summary_tab <- bind_rows(sim_summary, real_summary) %>% arrange(Dataset, GE, Array, Pedigree)
write.csv(summary_tab, file.path(outDir, "ImputationCV_summary.csv"), row.names = FALSE)
print(as.data.frame(summary_tab %>% select(Dataset, GE, Array, Pedigree, n_reps, conc_mean, conc_sd,
                                           conc_het_mean, r2_ds_mean, any_of(c("conc_truth_mean")))), digits = 4)

#---- Paired differences to no pedigree (identical masks, so pair by Rep and fold) ----
vs_noped <- per_fold %>%
  select(all_of(keys), fold, conc, conc_het, r2_ds) %>%
  pivot_longer(c(conc, conc_het, r2_ds), names_to = "metric") %>%
  group_by(Dataset, Rep, GE, Array, fold, metric) %>%
  filter(any(Pedigree == "noPed")) %>%
  mutate(diff = value - value[Pedigree == "noPed"]) %>%
  ungroup() %>%
  filter(Pedigree != "noPed")
# Simulation: mean over the folds of a replicate, then mean / SD over replicates (n = replicates).
# Real data: one CV run, so mean / SD over folds (n = folds).
vs_noped <- bind_rows(
  vs_noped %>% filter(Dataset == "Simulated") %>%
    group_by(Dataset, Rep, GE, Array, Pedigree, metric) %>%
    summarise(diff = mean(diff), .groups = "drop") %>%
    mutate(unit = "replicate"),
  vs_noped %>% filter(Dataset == "Real") %>% mutate(unit = "fold")) %>%
  group_by(Dataset, GE, Array, Pedigree, metric, unit) %>%
  summarise(n = n(), diff_mean = mean(diff), diff_sd = sd(diff),
            n_better = sum(diff > 0), n_worse = sum(diff < 0), .groups = "drop")
if (nrow(vs_noped) > 0) write.csv(vs_noped, file.path(outDir, "ImputationCV_vsNoPed.csv"), row.names = FALSE)

#---- By MAF and by role: fold-weighted within a CV run, then mean over replicates ----
by_group <- function(d, g) d %>%
  group_by(across(all_of(c(keys, g)))) %>%
  summarise(n = sum(n_masked), conc = weighted.mean(conc, n_masked, na.rm = TRUE),
            conc_het = weighted.mean(conc_het, n_masked, na.rm = TRUE), r2_ds = mean(r2_ds, na.rm = TRUE),
            .groups = "drop") %>%
  group_by(across(all_of(c("Dataset", "GE", "Array", "Pedigree", g)))) %>%
  summarise(n_reps = n(), n_masked_per_rep = mean(n),
            across(c(conc, conc_het, r2_ds), list(mean = ~ mean(.x, na.rm = TRUE), sd = ~ sd(.x, na.rm = TRUE))),
            .groups = "drop")
by_maf <- by_group(per_maf, "maf_bin")
by_role <- by_group(per_role, "role")
write.csv(by_maf, file.path(outDir, "ImputationCV_byMAF.csv"), row.names = FALSE)
write.csv(by_role, file.path(outDir, "ImputationCV_byRole.csv"), row.names = FALSE)

#---- Beagle DR2 vs empirical r2 per marker ----
dr2_bins <- c(0, 0.5, 0.8, 0.9, 0.95, 0.99, 1)
calib <- per_marker %>%
  filter(!is.na(r2_ds), !is.na(dr2_beagle)) %>%
  mutate(dr2_bin = cut(dr2_beagle, dr2_bins, include.lowest = TRUE)) %>%
  group_by(Dataset, GE, Array, Pedigree, dr2_bin) %>%
  summarise(n_markers = n(), dr2_beagle_mean = mean(dr2_beagle), r2_empirical_mean = mean(r2_ds), .groups = "drop")
calib_overall <- per_marker %>%
  filter(!is.na(r2_ds), !is.na(dr2_beagle)) %>%
  group_by(Dataset, GE, Array, Pedigree) %>%
  summarise(n_markers = n(), dr2_beagle_mean = mean(dr2_beagle), r2_empirical_mean = mean(r2_ds),
            cor_dr2_r2 = suppressWarnings(cor(dr2_beagle, r2_ds)), .groups = "drop")
write.csv(bind_rows(calib_overall %>% mutate(dr2_bin = "all"), calib),
          file.path(outDir, "ImputationCV_DR2_calibration.csv"), row.names = FALSE)
print(as.data.frame(calib_overall), digits = 3)

#---- Plots ----
ped_cols <- c("Maternal pedigree" = "#2a78d6", "Reconstructed pedigree" = "#eb6834", "No pedigree" = "#1baf7a")
ped_shapes <- c("Maternal pedigree" = 16, "Reconstructed pedigree" = 17, "No pedigree" = 15)
lab <- function(d) d %>% mutate(
  Pedigree = factor(c(matPed = "Maternal pedigree", recPed = "Reconstructed pedigree", noPed = "No pedigree")[Pedigree],
                    levels = names(ped_cols)),
  Panel = factor(ifelse(Dataset == "Real", "Real data", paste(Array, "array")),
                 levels = c("2k array", "50k array", "Real data")),
  GE = c(NoGE = "No genotyping\nerrors", WithGE = "With genotyping\nerrors", Real = "Real data")[GE],
  Facet = factor(ifelse(Dataset == "Real", "Real data", paste0(Array, " array, ", sub("\n", " ", tolower(GE)))),
                 levels = c(outer(c("2k", "50k"), c("no genotyping errors", "with genotyping errors"),
                                  \(a, g) paste0(a, " array, ", g)))[c(1, 3, 2, 4)] %>% c("Real data")))
theme_set(theme_minimal(base_size = 11) +
            theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
                  legend.position = "top", legend.title = element_blank(), strip.text = element_text(face = "bold")))
dodge <- position_dodge(width = 0.6)

# 1) Concordance, heterozygote concordance and dosage r2 per condition.
#    Simulation: one point per replicate (pooled over its folds). Real data: one point per fold.
d <- bind_rows(per_rep %>% filter(Dataset == "Simulated") %>% select(all_of(keys), conc, conc_het, r2_ds),
               per_fold %>% filter(Dataset == "Real") %>% select(all_of(keys), conc, conc_het, r2_ds)) %>%
  pivot_longer(c(conc, conc_het, r2_ds), names_to = "metric") %>%
  mutate(value = ifelse(metric == "r2_ds", value, 100 * value),
         metric = factor(metric, levels = c("conc", "conc_het", "r2_ds"),
                         labels = c("Concordance (%)", "Heterozygote concordance (%)", "Dosage r²"))) %>%
  lab()
p1 <- ggplot(d, aes(GE, value, colour = Pedigree, shape = Pedigree)) +
  stat_summary(fun = mean, geom = "crossbar", width = 0.45, linewidth = 0.4, position = dodge, show.legend = FALSE) +
  geom_point(size = 2, alpha = 0.7, position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.6)) +
  facet_grid(metric ~ Panel, scales = "free", space = "free_x", switch = "y") +
  scale_colour_manual(values = ped_cols, drop = FALSE) +
  scale_shape_manual(values = ped_shapes, drop = FALSE) +
  labs(x = NULL, y = NULL,
       caption = paste0("10-fold masking CV: imputed vs hidden genotype call. Bar = mean.\n",
                        "Simulation: points = replicates (pooled over folds). Real data: points = folds.")) +
  theme(strip.placement = "outside")
ggsave(file.path(outDir, "ImputationCV_Accuracy.png"), p1, width = 9, height = 8, dpi = 300, bg = "white")

# 2) Concordance by MAF
d2 <- lab(by_maf) %>% filter(!is.na(maf_bin))
p2 <- ggplot(d2, aes(maf_bin, 100 * conc_mean, colour = Pedigree, shape = Pedigree, group = Pedigree)) +
  geom_line(linewidth = 0.5, position = position_dodge(width = 0.3)) +
  geom_point(size = 2.2, position = position_dodge(width = 0.3)) +
  geom_errorbar(aes(ymin = 100 * (conc_mean - conc_sd), ymax = 100 * (conc_mean + conc_sd)),
                width = 0, linewidth = 0.4, position = position_dodge(width = 0.3), na.rm = TRUE) +
  facet_wrap(~ Facet, ncol = 3) +
  scale_colour_manual(values = ped_cols, drop = FALSE) +
  scale_shape_manual(values = ped_shapes, drop = FALSE) +
  labs(x = "Minor allele frequency", y = "Concordance (%)",
       caption = "Mean (± SD over replicates, simulation) of the fold-weighted concordance per MAF class.") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(outDir, "ImputationCV_byMAF.png"), p2, width = 9, height = 6, dpi = 300, bg = "white")

# 3) Is Beagle's DR2 calibrated? Mean empirical r2 per DR2 class
d3 <- lab(calib) %>% filter(n_markers >= 5)
if (nrow(d3) > 0) {
  p3 <- ggplot(d3, aes(dr2_beagle_mean, r2_empirical_mean, colour = Pedigree, shape = Pedigree)) +
    geom_abline(slope = 1, intercept = 0, linewidth = 0.4, linetype = "dashed", colour = "grey50") +
    geom_point(aes(size = n_markers), alpha = 0.6) +
    facet_wrap(~ Facet, ncol = 3) +
    scale_colour_manual(values = ped_cols, drop = FALSE) +
    scale_shape_manual(values = ped_shapes, drop = FALSE) +
    scale_size_area(max_size = 5, guide = "none") +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(x = "Beagle DR2 (mean over folds)", y = "Empirical dosage r² (CV)",
         caption = "Markers grouped by Beagle DR2; point size = number of markers. Dashed line: DR2 = empirical r².")
  ggsave(file.path(outDir, "ImputationCV_DR2_calibration.png"), p3, width = 9, height = 6, dpi = 300, bg = "white")
}

print(paste("Written to", outDir))
