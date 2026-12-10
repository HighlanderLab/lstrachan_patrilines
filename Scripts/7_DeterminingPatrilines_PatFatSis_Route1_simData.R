#######################################################################################################################
#************************************* Patriline determination - PatR2_NoGE_SNP2k_Haplo2 *******************************
#######################################################################################################################
# Route 2: Using mother info only - Haplo2
# Running 2K, NoGE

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
fathers_id_all <- Sim_pedigree_mat$father
father_id_1 <- paste(fathers_id_all, "1", sep = "_")

true_haplotypes <- pullSnpHaplo(PopMerged)

#since they're coded as identical diploids we can just use one of them
father_haplotypes_1 <- true_haplotypes[rownames(true_haplotypes) %in% father_id_1,]

#replace _1 with _paternal so that it can all be compared 
# (names taken from the rows themselves, so they do not depend on the row order of PopMerged)
father_haplotype_pat <- father_haplotypes_1
rownames(father_haplotype_pat) <- sub("_1$", "_paternal", rownames(father_haplotypes_1))

# Define the thresholds you want to test (takes a good while to run)
sister_thresholds <- c(1.0, 0.95, 0.90, 0.85, 0.75)
father_test_thresholds <- c(1,0.95, 0.9)

if (trueData == FALSE) {
  print("True data is false")
  # recPed keeps the original output name; matPed / noPed get the phasing as a suffix
  name <- paste0("PatFatSis_", GEType, "_SNP", SNPArray, "_Route1", if (phasing != "recPed") paste0("_", phasing))
  data_type <- paste0(GEType, "_", SNPArray)
  step5_in <- route1_step5_input(GEType, SNPArray, phasing)
  recon_pedigree <- step5_in$recon_pedigree
  results_arg <- step5_in$results
  print(paste0("Phasing pedigree: ", phasing))
} else if (trueData == TRUE) {
  print("True data is true")
  name <- "PatFatSis_SimTrue_Route1"
  Step5_name <- "Route1_SimTrue"
  data_type <- "True"
  results_arg <- get(Step5_name)$real_results_flipped 
  colnames(results_arg) <- colnames(true_haplotypes)
  recon_pedigree <- NULL
}

print(paste0("Running ", name))

result <- run_paternity_tests(results_arg = results_arg,
                              sister_thresholds = sister_thresholds,
                              father_test_thresholds = father_test_thresholds,
                              pedigree = Sim_pedigree_mat,
                              recon_pedigree = recon_pedigree,
                              father_haplotypes = father_haplotype_pat,
                              data_type = data_type,
                              haplo_assignment_type = "Used recon pedigree")

save(result, file = paste0("Pipeline/7_", name, ".Rdata"))
print(paste0("Done: ", name))
