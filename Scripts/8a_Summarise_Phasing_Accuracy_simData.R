#######################################################################################################################
#*****  8: Summarise imputation and phasing accuracy across replicates (simulated data)  *****
#######################################################################################################################
# Reads SimRep<r>/Pipeline/5b_Phasing_Accuracy.RData (from 5b_Phasing_Accuracy_simData.R) for every replicate
# that has it, and writes to <workingDir>/Outputs_PhasingAccuracy/:
#   PhasingAccuracy_perRep.csv      one row per replicate x condition x stage x route (workers only)
#                                   (Pedigree = pedigree given to Beagle; Route = pedigree used by step 5 to assign
#                                   parent of origin: Route1 dam + reconstructed sire, Route2 dam only; NA before flipping)
#   PhasingAccuracy_summary.csv     mean and SD over replicates
#   ImputationAccuracy_perRep.csv   imputation / genotype accuracy per replicate x condition
#   LabelCheck_allReps.csv          pedigree seen by Beagle? / step-4 ID mix-ups, per replicate x condition
#   PhasingAccuracy_SER.png, PhasingAccuracy_ParentOfOrigin.png, PhasingAccuracy_ChrClass.png
#
# Usage: Rscript 8_Summarise_Phasing_Accuracy_simData.R <workingDir> [nRep]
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
outDir <- file.path(workingDir, "Outputs_PhasingAccuracy")
dir.create(outDir, showWarnings = FALSE)

phase_all <- list(); imput_all <- list(); labels_all <- list()
for (r in seq_len(nRep)) {
  f <- file.path(workingDir, paste0("SimRep", r), "Pipeline", "5b_Phasing_Accuracy.RData")
  if (!file.exists(f)) { message("Missing: ", f); next }
  e <- new.env(); load(f, envir = e)
  phase_all[[length(phase_all) + 1]] <- e$phase_acc
  imput_all[[length(imput_all) + 1]] <- e$imput_acc
  labels_all[[length(labels_all) + 1]] <- e$label_check
}
phase_acc <- bind_rows(phase_all)
imput_acc <- bind_rows(imput_all)
label_check <- bind_rows(labels_all)
# 5b files written before 2026-11-30 have no Route column: there recPed was flipped by Route 1 and matPed by Route 2
if (!"Route" %in% names(phase_acc)) phase_acc$Route <- NA_character_
phase_acc <- phase_acc %>%
  mutate(Route = ifelse(Stage == "flipped" & is.na(Route), ifelse(Pedigree == "recPed", "Route1", "Route2"), Route))
write.csv(label_check, file.path(outDir, "LabelCheck_allReps.csv"), row.names = FALSE)

# A flipped result is only an accuracy of the method if the step-4 IDs it was built on were right
# (Route1 also uses the DPQ haplotypes as "sire", so a DPQ mix-up contaminates it too).
# noPed: no pedigree given to Beagle, so pedigree_used is NA; labels_ok checks the noPed step-5 objects
# (5b files from before 2026-11-30 have no noPed label_check row: labels_ok NA there too).
label_ok <- label_check %>%
  transmute(Rep, GE, Array, Pedigree, pedigree_used = ped_ids_in_vcf > 0.99, labels_ok = n_wrong_label == 0)

#---- Phasing: pooled per replicate x condition x stage, workers only ----
per_rep <- phase_acc %>%
  filter(role == "worker") %>%
  group_by(Rep, GE, Array, Pedigree, Stage, Route) %>%
  summarise(
    n_workers        = n_distinct(id),
    het_per_worker   = sum(n_het) / n_distinct(id),
    geno_err_pct     = 100 * sum(geno_err) / sum(n_snp),
    SER_pct          = 100 * sum(n_switch) / sum(pmax(n_het - 1, 0)),
    pointflip_share  = sum(2 * n_pointflip) / sum(n_switch),
    long_sw_per_wkr  = sum(n_longswitch) / n_distinct(id),
    PoO_pct          = 100 * sum(orient_h1 * n_het, na.rm = TRUE) / sum(n_het),
    phase_major_pct  = 100 * sum(phase_major * n_het, na.rm = TRUE) / sum(n_het),
    conc_all_old_pct = 100 * mean(conc_all),
    chr_correct      = mean(chr_class == "correct", na.rm = TRUE),
    chr_switched     = mean(chr_class == "switched", na.rm = TRUE),
    chr_inverted     = mean(chr_class == "inverted", na.rm = TRUE),
    .groups = "drop") %>%
  left_join(label_ok, by = c("Rep", "GE", "Array", "Pedigree")) %>%
  # Parent-of-origin and chromosome classes are meaningless before flipping (haplotype order is arbitrary)
  mutate(across(c(PoO_pct, chr_correct, chr_switched, chr_inverted), ~ ifelse(Stage == "phased", NA, .x)),
         flipped_valid = ifelse(Stage == "flipped", labels_ok, NA))
write.csv(per_rep, file.path(outDir, "PhasingAccuracy_perRep.csv"), row.names = FALSE)

summary_tab <- per_rep %>%
  group_by(GE, Array, Pedigree, Stage, Route, pedigree_used, flipped_valid) %>%
  summarise(n_reps = n(),
            across(c(SER_pct, pointflip_share, long_sw_per_wkr, PoO_pct, phase_major_pct, conc_all_old_pct,
                     chr_correct, chr_switched, chr_inverted),
                   list(mean = ~ mean(.x, na.rm = TRUE), sd = ~ sd(.x, na.rm = TRUE))),
            .groups = "drop") %>%
  arrange(Stage, Route, GE, Array, Pedigree)
write.csv(summary_tab, file.path(outDir, "PhasingAccuracy_summary.csv"), row.names = FALSE)
print(as.data.frame(summary_tab %>% select(GE, Array, Pedigree, Stage, Route, pedigree_used, flipped_valid, n_reps,
                                           SER_pct_mean, SER_pct_sd, PoO_pct_mean, chr_correct_mean)), digits = 3)

#---- Imputation ----
imput_rep <- imput_acc %>%
  group_by(Rep, GE, Array, Pedigree) %>%
  summarise(missing_pct      = 100 * sum(n_missing) / sum(n_snp),
            imputed_conc_pct = 100 * sum(imputed_correct) / sum(n_missing),
            input_err_pct    = 100 * sum(n_input_err) / sum(n_snp - n_missing),
            n_changed_calls  = sum(n_changed),
            n_corrected      = sum(n_corrected),
            output_err_pct   = 100 * sum(n_output_err) / sum(n_snp),
            .groups = "drop")
write.csv(imput_rep, file.path(outDir, "ImputationAccuracy_perRep.csv"), row.names = FALSE)
print(as.data.frame(imput_rep %>% group_by(GE, Array, Pedigree) %>%
                      summarise(across(-Rep, \(x) mean(x, na.rm = TRUE)), .groups = "drop")), digits = 4)

#---- Plots ----
ped_cols <- c("No pedigree" = "#6b6b6b", "Maternal pedigree" = "#2a78d6", "Reconstructed pedigree" = "#eb6834")
ped_labels <- c(noPed = "No pedigree", matPed = "Maternal pedigree", recPed = "Reconstructed pedigree")
lab <- function(d) d %>% mutate(
  Pedigree = factor(unname(ped_labels[Pedigree]), levels = names(ped_cols)),
  Array = factor(Array, levels = c("2k", "50k"), labels = c("2k array", "50k array")),
  GE = ifelse(GE == "NoGE", "No genotyping errors", "With genotyping errors"))
route_labels <- c(Route1 = "Route 1: dam + reconstructed sire", Route2 = "Route 2: dam only")
lab_route <- function(d) d %>% mutate(Route = factor(unname(route_labels[Route]), levels = unname(route_labels)))
theme_set(theme_minimal(base_size = 11) +
            theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
                  legend.position = "top", legend.title = element_blank(), strip.text = element_text(face = "bold")))
dodge <- position_dodge(width = 0.6)

# 1) Switch-error rate (before flipping; flipping does not change it)
d <- lab(per_rep %>% filter(Stage == "phased")) %>%
  mutate(GE = ifelse(Pedigree == "No pedigree" | pedigree_used, GE, paste0(GE, "\n(pedigree NOT used by Beagle)")))
p1 <- ggplot(d, aes(GE, SER_pct, colour = Pedigree, shape = Pedigree)) +
  stat_summary(fun = mean, geom = "crossbar", width = 0.45, linewidth = 0.4, position = dodge, show.legend = FALSE) +
  geom_point(size = 2.2, alpha = 0.75, position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.6)) +
  facet_wrap(~ Array, scales = "free_y") +
  scale_colour_manual(values = ped_cols) +
  labs(x = NULL, y = "Switch-error rate (%)",
       caption = "Workers; switches between consecutive heterozygous sites with correct genotype.\nPoints = replicates, bar = mean. Separate y-axis per array.")
ggsave(file.path(outDir, "PhasingAccuracy_SER.png"), p1, width = 8, height = 4.5, dpi = 300, bg = "white")

# 2) Parent-of-origin accuracy after flipping (only conditions whose haplotypes were attached to the right IDs).
# Rows = route (pedigree step 5 used to assign parent of origin), colour = pedigree given to Beagle.
d <- droplevels(lab_route(lab(per_rep %>% filter(Stage == "flipped", flipped_valid))))
if (nrow(d) > 0) {
  p2 <- ggplot(d, aes(GE, PoO_pct, colour = Pedigree, shape = Pedigree)) +
    stat_summary(fun = mean, geom = "crossbar", width = 0.45, linewidth = 0.4, position = dodge, show.legend = FALSE) +
    geom_point(size = 2.2, alpha = 0.75, position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.6)) +
    facet_grid(Route ~ Array, scales = "free_y") +
    scale_colour_manual(values = ped_cols) +
    labs(x = NULL, y = "Parent-of-origin accuracy (% heterozygous sites)",
         caption = paste("After flipping. Colour = pedigree given to Beagle; rows = pedigree used to assign parent of origin.",
                         "Only conditions where the haplotypes were attached to the right IDs.", sep = "\n"))
  ggsave(file.path(outDir, "PhasingAccuracy_ParentOfOrigin.png"), p2, width = 8, height = 7, dpi = 300, bg = "white")

  # 3) Chromosome classes after flipping
  d3 <- d %>%
    group_by(GE, Array, Route, Pedigree) %>%
    summarise(Correct = mean(chr_correct), Switched = mean(chr_switched), Inverted = mean(chr_inverted), .groups = "drop") %>%
    pivot_longer(c(Correct, Switched, Inverted), names_to = "Class", values_to = "share") %>%
    mutate(Class = factor(Class, levels = c("Inverted", "Switched", "Correct")))
  p3 <- ggplot(d3, aes(Pedigree, share, fill = Class)) +
    geom_col(width = 0.6, colour = "white", linewidth = 0.5) +
    facet_grid(GE ~ Array + Route, scales = "free_x", space = "free_x",
               labeller = labeller(Route = c(setNames(c("Route 1", "Route 2"), route_labels)))) +
    scale_x_discrete(labels = c("No pedigree" = "None", "Maternal pedigree" = "Maternal", "Reconstructed pedigree" = "Reconstr.")) +
    scale_fill_manual(values = c(Correct = "#2a78d6", Switched = "#86b6ef", Inverted = "#eb6834")) +
    scale_y_continuous(labels = scales::percent) +
    labs(x = "Pedigree given to Beagle", y = "Worker chromosomes",
         caption = paste("Correct: >=95% of het sites with the right parent; inverted: <=5%; switched: in between.",
                         "Route 1: dam + reconstructed sire; Route 2: dam only (pedigree used to assign parent of origin).", sep = "\n"))
  ggsave(file.path(outDir, "PhasingAccuracy_ChrClass.png"), p3, width = 11, height = 5, dpi = 300, bg = "white")
}

print(paste("Written to", outDir))
