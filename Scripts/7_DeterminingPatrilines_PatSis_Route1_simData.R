#######################################################################################################################
#************************************* Patriline determination - PatR2_NoGE_SNP2k_Haplo1 *******************************
#######################################################################################################################
# Route 1: Using mother and father info - Haplo1
# Running 2K, noGE

rm(list = ls())
library(AlphaSimR)


args = commandArgs(trailingOnly=TRUE)
Rep = args[1]
workingDir = args[2]
trueData = as.logical(args[3])
GEType_input = args[4]
SNPArray_input = args[5]
# Optional 6th argument: the pedigree Beagle phased with, recPed (default, main step 5) | matPed | noPed
# (extra step-5 files). Ignored for the true haplotypes.
phasing = if (length(args) >= 6) args[6] else "recPed"
if (!phasing %in% c("recPed", "matPed", "noPed")) stop("6th argument must be recPed, matPed or noPed, not '", phasing, "'")

repDir = paste0(workingDir, "/SimRep", Rep, "/")
setwd(repDir)

source(paste0(workingDir, "/Scripts/7_DeterminingPatrilines_functions.R"))
load("Pipeline/5_Haplotype_ParentAssignments.RData")

GEType <- GEType_input
SNPArray <- SNPArray_input

print("After loading data")
print(paste0("GEtype: ", GEType))
print(paste0("SNPArray: ", SNPArray))

Sim_pedigree_mat <- read.csv("Data/worker_pedigree.csv")
sister_thresholds <- c(1.0, 0.95, 0.90, 0.85, 0.75)

if (trueData == FALSE) {
  # recPed keeps the original output name; matPed / noPed get the phasing as a suffix
  name <- paste0("PatSis_", GEType, "_SNP", SNPArray, "_Route1", if (phasing != "recPed") paste0("_", phasing))
  step5_in <- route1_step5_input(GEType, SNPArray, phasing)
  recon_pedigree <- step5_in$recon_pedigree
  data_type <- paste0(GEType, "_", SNPArray)
  results_arg <- step5_in$results
  print(paste0("Phasing pedigree: ", phasing))
} else if (trueData == TRUE) {
  name <- "PatSis_SimTrue_Route1"
  Step5_name <- "Route1_SimTrue"
  recon_pedigree <- NULL
  data_type <- "True"
  results_arg <- get(Step5_name)$real_results_flipped
}

print(paste0("Running ", name))

result <- run_sister_clustering_tests(results_arg = results_arg,
                                                    sister_thresholds = sister_thresholds,
                                                    pedigree = Sim_pedigree_mat,
                                                    recon_pedigree = recon_pedigree,
                                                    simulated = TRUE,
                                                    data_type = data_type,
                                                    haplo_assignment_type = "Used recon pedigree")

save(result, file = paste0("Pipeline/7_", name, ".Rdata"))
print(paste0("Done: ", name))
