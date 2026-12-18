#######################################################################################################################
#************ Calculating Gametic Mendelian Sampling Values *************
#######################################################################################################################

# To assess the accuracy of haplotype parent-of-origin assignments, we calculated the 
# gametic Mendelian sampling values using both simulated and real data.
#
# According to Wright's pedigree model (Wright, 1921), the genetic value of an individual (g_i)
# is the sum of the average of their parental genetic values and a Mendelian sampling term (r_i):
#
#   g_i = 0.5 * g_m(i) + 0.5 * g_p(i) + r_i
#
# Here, g_m(i) and g_p(i) represent the genetic values of the mother and father, respectively.
# The term r_i captures the deviation due to Mendelian sampling (random inheritance).
#
# For our analysis, we extended this model to the haplotype level to evaluate deviations more precisely.
# We separated the maternal and paternal contributions as follows:
#
#   g_i_maternal = 0.5 * g_m(i)_1 + 0.5 * g_m(i)_2 + r_i_maternal
#   g_i_paternal = 0.5 * g_p(i)_1 + 0.5 * g_p(i)_2 + r_i_paternal
#
# This allows us to isolate the Mendelian sampling deviations (r_i_maternal and r_i_paternal)
# for each parent, using phased haplotype information.

############################################################################################################
#**••• Functions and library  •••**
############################################################################################################

rm(list = ls())

args = commandArgs(trailingOnly=TRUE)
Rep = args[1]
workingDir = args[2]
softwareDir = args[3]
pathToPlink <- softwareDir
pathToBeagle <- softwareDir

repDir = paste0(workingDir, "/SimRep", Rep, "/")

# Set working directory
setwd(repDir)

library(ggplot2)
library(gridExtra)
library(cowplot) 

source(paste0(workingDir, "/Scripts/6_Checking_Gametic_MendelianSampling_Values_functions.R"))

############################################################################################################
#**••• Get the file we need to run •••**
############################################################################################################

#LOAD Rdata from script 7_Haplotype_ParentAssignments

print("Loading RData file from 5_Haplotype_ParentAssignments.RData...")
load("Pipeline/5_Haplotype_ParentAssignments.RData")
#Needs to contain the mat and rec pedigrees (including the filtered ones), true haplotypes, map files, and the assigned haplotypes for Route1 and Route2. 
print("RData file loaded successfully.")

# --- Simulated Pedigrees ---
#Pedigree prior to reconstruction 
Sim_pedigree_mat<- Worker_pedigree #To avoid confusion 

#Pedigree post reconstruction (with AlphaAssign) will load with previous script Rdata: 
colnames(Rec_pedigree_2k_NoGE) <- c("id", "dpc", "mother")
colnames(Rec_pedigree_2k_WithGE) <- c("id", "dpc", "mother")
colnames(Rec_pedigree_50k_NoGE) <- c("id", "dpc", "mother")
colnames(Rec_pedigree_50k_WithGE) <- c("id", "dpc", "mother")

colnames(Rec_pedigree_2k_NoGE_filtered) <- c("id", "dpc", "mother")
colnames(Rec_pedigree_2k_WithGE_filtered) <- c("id", "dpc", "mother")
colnames(Rec_pedigree_50k_NoGE_filtered) <- c("id", "dpc", "mother")
colnames(Rec_pedigree_50k_WithGE_filtered) <- c("id", "dpc", "mother")

############################################################################################################
#**••• Route 1 - with reconstructed pedigree and both parents info •••**
############################################################################################################

# Extract IDs from the target matrix (the smaller one)
target_ids <- sub("_.*", "", rownames(Route1_SimTrue$real_results_flipped))
# Get unique IDs to make the filtering more efficient
unique_target_ids <- unique(target_ids)

# Extract IDs from the large matrix
true_haplo_ids <- sub("_.*", "", rownames(true_haplotypes))

# Filter true_haplotypes
true_haplotypes_filtered <- true_haplotypes[true_haplo_ids %in% unique_target_ids, ]

# Verify the results
dim(true_haplotypes_filtered)


print("Analysis for route 1")
#** SIMULATED **|
print("True haplotypes")
colnames(Route1_SimTrue$real_results_flipped) <- colnames(true_haplotypes)
Route1_Gametic_True <- calculate_gametic_relatedness_R1(sorted_offspring_haplotypes = Route1_SimTrue$real_results_flipped , all_haplotypes = true_haplotypes, pedigree = Worker_pedigree) 
Route1_Gametic_True$Phasing <- "True"

print("2K NoGE")
Route1_Gametic_NoGE_phased_SNP2k <- calculate_gametic_relatedness_R1(sorted_offspring_haplotypes = Route1_NoGE_SNP2k$results_flipped, all_haplotypes = NoGE_SNP2k_PhasedHaplotypes_recPed, pedigree = Rec_pedigree_2k_NoGE_filtered)
Route1_Gametic_NoGE_phased_SNP2k$Phasing <- "Phased_NoGE_2k"

print("2K WithGE")
Route1_Gametic_WithGE_phased_SNP2k <- calculate_gametic_relatedness_R1(sorted_offspring_haplotypes = Route1_WithGE_SNP2k$results_flipped, all_haplotypes = WithGE_SNP2k_PhasedHaplotypes_recPed, pedigree = Rec_pedigree_2k_WithGE_filtered)
Route1_Gametic_WithGE_phased_SNP2k$Phasing <- "Phased_WithGE_2k"

print("50K NoGE")
Route1_Gametic_NoGE_phased_SNP50k <- calculate_gametic_relatedness_R1(sorted_offspring_haplotypes = Route1_NoGE_SNP50k$results_flipped, all_haplotypes = NoGE_SNP50k_PhasedHaplotypes_recPed, pedigree = Rec_pedigree_50k_NoGE_filtered)
Route1_Gametic_NoGE_phased_SNP50k$Phasing <- "Phased_NoGE_50k"

print("50K WithGE")
Route1_Gametic_WithGE_phased_SNP50k <- calculate_gametic_relatedness_R1(sorted_offspring_haplotypes = Route1_WithGE_SNP50k$results_flipped, all_haplotypes = WithGE_SNP50k_PhasedHaplotypes_recPed, pedigree = Rec_pedigree_50k_WithGE_filtered)
Route1_Gametic_WithGE_phased_SNP50k$Phasing <- "Phased_WithGE_50k"


Route1_Mendelian_sim_df <- rbind(Route1_Gametic_True, Route1_Gametic_NoGE_phased_SNP2k, Route1_Gametic_WithGE_phased_SNP2k, Route1_Gametic_NoGE_phased_SNP50k, Route1_Gametic_WithGE_phased_SNP50k)
# Pedigree = the pedigree Beagle phased with (True = true haplotypes); Phasing = data type, as before
Route1_Mendelian_sim_df$Pedigree <- ifelse(Route1_Mendelian_sim_df$Phasing == "True", "True", "recPed")

#** Route 1 on the matPed and noPed phasings **
# The main step 5 runs Route 1 only on the recPed phasing. Route 1 on the matPed and noPed phasings comes from the
# extra step-5 scripts (5_Haplotype_ParentAssignments_matPed_Route1_simData.R, 5_Haplotype_ParentAssignments_noPed_simData.R).
# Each file is loaded into its own environment, so its objects (e.g. the rebuilt *_PhasedHaplotypes_matPed, which
# include the DPCs) do not replace the main step-5 objects used for Route 1 recPed and Route 2.
# The reconstructed pedigree is the main file's; stops if the extra file used a different one.
extra_step5 <- c(matPed = "Pipeline/5_Haplotype_ParentAssignments_matPed_Route1.RData",
                 noPed  = "Pipeline/5_Haplotype_ParentAssignments_noPed.RData")
same_pedigree <- function(a, b) {  # same rows and values, column names ignored (renamed above)
  nrow(a) == nrow(b) && ncol(a) == ncol(b) &&
    all(sapply(seq_len(ncol(a)), function(j) identical(as.character(a[[j]]), as.character(b[[j]]))))
}
for (ph in names(extra_step5)) {
  if (!file.exists(extra_step5[[ph]])) stop("Missing ", extra_step5[[ph]], " - run its step-5 script first")
  env_ph <- new.env()
  load(extra_step5[[ph]], envir = env_ph)
  for (arr in c("2k", "50k")) for (GE in c("NoGE", "WithGE")) {
    print(paste("Route 1", ph, GE, arr))
    r1_name <- paste0("Route1_", GE, "_SNP", arr, "_", ph)
    hap_name <- paste0(GE, "_SNP", arr, "_PhasedHaplotypes_", ph)
    ped_name <- paste0("Rec_pedigree_", arr, "_", GE, "_filtered")
    missing_obj <- setdiff(c(r1_name, hap_name, ped_name), ls(env_ph))
    if (length(missing_obj) > 0) stop(extra_step5[[ph]], " lacks: ", paste(missing_obj, collapse = ", "))
    if (!same_pedigree(get(ped_name), get(ped_name, envir = env_ph))) {
      stop(ped_name, " in ", extra_step5[[ph]], " differs from the main step-5 file")
    }
    res <- calculate_gametic_relatedness_R1(sorted_offspring_haplotypes = get(r1_name, envir = env_ph)$results_flipped,
                                            all_haplotypes = get(hap_name, envir = env_ph),
                                            pedigree = get(ped_name))
    res$Phasing <- paste0("Phased_", GE, "_", arr)
    res$Pedigree <- ph
    Route1_Mendelian_sim_df <- rbind(Route1_Mendelian_sim_df, res)
  }
  rm(env_ph)
}
print(table(Route1_Mendelian_sim_df$Pedigree, Route1_Mendelian_sim_df$Phasing))

dir.create("Outputs/MendelianSampling", showWarnings = FALSE, recursive = TRUE)
print("Saving Route 1 Mendelian sampling values for simulated data")
save(Route1_Mendelian_sim_df, file = "Outputs/MendelianSampling/Route1_Mend_Sim.Rdata")

print("Plotting for route 1")
#•• Plotting •• (one figure per phasing pedigree; the plotting function selects rows by Phasing only)
phased_types <- c("Phased_NoGE_2k", "Phased_WithGE_2k", "Phased_NoGE_50k", "Phased_WithGE_50k")
Route1_plot <- Plotting_Gametic_R1(df = Route1_Mendelian_sim_df[Route1_Mendelian_sim_df$Pedigree %in% c("True", "recPed"), ],
                                   phased_type = c("True", phased_types), plotting_styles = "density")
ggsave(plot = Route1_plot, filename = "Outputs/MendelianSampling/Route1.png", width = 25, height = 10)
for (ph in names(extra_step5)) {
  p <- Plotting_Gametic_R1(df = Route1_Mendelian_sim_df[Route1_Mendelian_sim_df$Pedigree == ph, ],
                           phased_type = phased_types, plotting_styles = "density")
  ggsave(plot = p, filename = paste0("Outputs/MendelianSampling/Route1_", ph, ".png"), width = 20, height = 10)
}

############################################################################################################
#**••• Route 2 - with maternal pedigree and maternal info only •••**
############################################################################################################

print("Analysis for route 2")
#** SIMULATED **
print("True haplotypes")
colnames(Route2_SimTrue$real_results_flipped) <- colnames(true_haplotypes)#[1:3200]
Route2_Gametic_TRUE <- calculate_gametic_relatedness_R2(sorted_offspring_haplotypes = Route2_SimTrue$real_results_flipped , all_haplotypes = true_haplotypes, pedigree = Worker_pedigree) # use true_haplotypes [,1:3200] if using the 1 chromosome version 
Route2_Gametic_TRUE$Phasing <- "True"

print("2K NoGE")
Route2_Gametic_NoGE_phased_2k <- calculate_gametic_relatedness_R2(sorted_offspring_haplotypes = Route2_NoGE_SNP2k$phased_results_flipped, all_haplotypes = NoGE_SNP2k_PhasedHaplotypes_matPed, pedigree = Worker_pedigree)
Route2_Gametic_NoGE_phased_2k$Phasing <- "Phased_NoGE_2k"

print("2K WithGE")
Route2_Gametic_WithGE_phased_2k <- calculate_gametic_relatedness_R2(sorted_offspring_haplotypes = Route2_WithGE_SNP2k$phased_results_flipped, all_haplotypes = WithGE_SNP2k_PhasedHaplotypes_matPed, pedigree = Worker_pedigree)
Route2_Gametic_WithGE_phased_2k$Phasing <- "Phased_WithGE_2k"

print("50K NoGE")
Route2_Gametic_NoGE_phased_50k <- calculate_gametic_relatedness_R2(sorted_offspring_haplotypes = Route2_NoGE_SNP50k$phased_results_flipped, all_haplotypes = NoGE_SNP50k_PhasedHaplotypes_matPed, pedigree = Worker_pedigree)
Route2_Gametic_NoGE_phased_50k$Phasing <- "Phased_NoGE_50k"

print("50K WithGE")
Route2_Gametic_WithGE_phased_50k <- calculate_gametic_relatedness_R2(sorted_offspring_haplotypes = Route2_WithGE_SNP50k$phased_results_flipped, all_haplotypes = WithGE_SNP50k_PhasedHaplotypes_matPed, pedigree = Worker_pedigree)
Route2_Gametic_WithGE_phased_50k$Phasing <- "Phased_WithGE_50k"


Route2_Mendelian_sim_df <- rbind(Route2_Gametic_TRUE, Route2_Gametic_NoGE_phased_2k, Route2_Gametic_WithGE_phased_2k, Route2_Gametic_NoGE_phased_50k, Route2_Gametic_WithGE_phased_50k)
Route2_Mendelian_sim_df$Pedigree <- ifelse(Route2_Mendelian_sim_df$Phasing == "True", "True", "matPed")

# Route 2 on the noPed phasing (added 2026-12-11, as for Route 1 above): Route2_<GE>_SNP<arr>_noPed and the noPed
# per-ID haplotypes from the noPed step 5 (5_Haplotype_ParentAssignments_noPed_simData.R), loaded into their own
# environment so nothing in the main step-5 workspace is replaced. Rows get Pedigree = "noPed".
f_noPed <- "Pipeline/5_Haplotype_ParentAssignments_noPed.RData"
if (!file.exists(f_noPed)) stop("Missing ", f_noPed, " - run its step-5 script first")
env_np <- new.env()
load(f_noPed, envir = env_np)
for (arr in c("2k", "50k")) for (GE in c("NoGE", "WithGE")) {
  print(paste("Route 2 noPed", GE, arr))
  r2_name <- paste0("Route2_", GE, "_SNP", arr, "_noPed")
  hap_name <- paste0(GE, "_SNP", arr, "_PhasedHaplotypes_noPed")
  missing_obj <- setdiff(c(r2_name, hap_name), ls(env_np))
  if (length(missing_obj) > 0) stop(f_noPed, " lacks: ", paste(missing_obj, collapse = ", "))
  res <- calculate_gametic_relatedness_R2(sorted_offspring_haplotypes = get(r2_name, envir = env_np)$phased_results_flipped,
                                          all_haplotypes = get(hap_name, envir = env_np), pedigree = Worker_pedigree)
  res$Phasing <- paste0("Phased_", GE, "_", arr)
  res$Pedigree <- "noPed"
  Route2_Mendelian_sim_df <- rbind(Route2_Mendelian_sim_df, res)
}
rm(env_np)
print(table(Route2_Mendelian_sim_df$Pedigree, Route2_Mendelian_sim_df$Phasing))

print("Saving Route 2 Mendelian sampling values for simulated data")
save(Route2_Mendelian_sim_df, file = "Outputs/MendelianSampling/Route2_Mend_Sim.Rdata")

print("Plotting for route 2")
#•• Plotting •• (main plot: matPed phasing as before; the noPed rows get their own plot)
Route2_main_df <- Route2_Mendelian_sim_df[Route2_Mendelian_sim_df$Pedigree %in% c("True", "matPed"), ]
Plotting_Gametic_R2(df = Route2_main_df, phased_type = c("True", "Phased_NoGE_2k", "Phased_WithGE_2k", "Phased_NoGE_50k", "Phased_WithGE_50k"), plotting_styles = c("density"))
Route2_plot <- Plotting_Gametic_R2(df = Route2_main_df, phased_type = c("True","Phased_NoGE_2k", "Phased_WithGE_2k", "Phased_NoGE_50k", "Phased_WithGE_50k"), plotting_styles = c("density"))
Route2_noPed_plot <- Plotting_Gametic_R2(df = Route2_Mendelian_sim_df[Route2_Mendelian_sim_df$Pedigree == "noPed", ],
                                         phased_type = phased_types, plotting_styles = "density")
ggsave(plot = Route2_noPed_plot, filename = "Outputs/MendelianSampling/Route2_noPed.png", width = 20, height = 10)


save.image(file = "Pipeline/6_Checking_Gametic_MendelianSampling.Rdata")