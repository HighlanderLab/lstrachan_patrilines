#######################################################################################################################
#***** Step 5, matPed + Route 1: parent-of-origin assignment with the reconstructed pedigree on the matPed phasing *****
#######################################################################################################################
# The main step 5 runs Route 1 only on the recPed phasing and Route 2 only on the matPed phasing. This script adds
# Route 1 on the matPed phasing, so Route 1 (dam + reconstructed sire for the assignment) can be compared across all
# three phasings: recPed (main step 5), matPed (this script) and noPed (5_Haplotype_ParentAssignments_noPed_simData.R).
# Runs on its own after the main step 5 and does not touch its outputs.
#
# The step-4 <GE>_SNP<arr>_PhasedHaplotypes_matPed objects were built from the maternal pedigree file, whose sire
# column is 0, so they lack the DPCs that Route 1 uses as sires. They are rebuilt here from the same matPed Beagle
# output (<GE>_SNP<n>_matPedigree_AllChrs) with the reconstructed-pedigree file, which selects all IDs Route 1 needs;
# the rows of IDs already in the step-4 objects must be identical (stops otherwise).
#
# Inputs:
#   Pipeline/4_Converting_PhasedVCF.Rdata              -> <GE>_SNP<n>_matPedigree_AllChrs, step-4 matPed objects,
#                                                         Haplotype_using_pedigree() (step-4 functions)
#   Outputs/AlphaAssign/Alpha_pedigree_<arr>_<GE>.txt  -> reconstructed pedigree
#   Data/Sim_<GE>/SNP_<n>_<GE>_QC_ACformat.map         -> marker map
# Output: Pipeline/5_Haplotype_ParentAssignments_matPed_Route1.RData with
#   <GE>_SNP<arr>_PhasedHaplotypes_matPed   rebuilt matPed haplotypes per ID (incl. the DPCs)
#   Route1_<GE>_SNP<arr>_matPed             same structure as Route1_<GE>_SNP<arr> (results_flipped etc.)
#   Rec_pedigree_<arr>_<GE>_filtered        the pedigree used
# The output is saved after every condition, so finished conditions are kept if the job stops.
#
# Usage: Rscript 5_Haplotype_ParentAssignments_matPed_Route1_simData.R <Rep> <workingDir> <softwareDir>

rm(list = ls())
{
  library(Eagle)
  library(tidyr)
  library(AlphaSimR)
  library(SIMplyBee)
  library(readr)
  library(genio)
  library(ggplot2)
  library(dplyr)
  library(vcfR)
  library(tibble)
}

args_matR1 <- commandArgs(trailingOnly = TRUE)
if (length(args_matR1) < 3) stop("Usage: Rscript 5_Haplotype_ParentAssignments_matPed_Route1_simData.R <Rep> <workingDir> <softwareDir>")

source(paste0(args_matR1[2], "/Scripts/5_Haplotype_ParentAssignments_functions.R"))

# Step-4 workspace, loaded after the step-5 functions as in the main step 5 (so shared helper functions,
# convert_genotypes and order_by_prefix, are the same versions). It also restores step 4's own Rep/paths,
# so they are set again from this script's arguments afterwards.
setwd(paste0(args_matR1[2], "/SimRep", args_matR1[1], "/"))
print("Loading Pipeline/4_Converting_PhasedVCF.Rdata")
load("Pipeline/4_Converting_PhasedVCF.Rdata")

Rep <- args_matR1[1]
workingDir <- args_matR1[2]
softwareDir <- args_matR1[3]
repDir <- paste0(workingDir, "/SimRep", Rep, "/")
setwd(repDir)
print(paste("Rep", Rep, "- Route 1 on the matPed phasing"))

if (!exists("Haplotype_using_pedigree")) {
  source(paste0(workingDir, "/Scripts/4_Converting_PhasedVCF_functions.R"))
}

GEs <- c("NoGE", "WithGE")
arrays <- c("2k" = "4", "50k" = "5")

missing_in <- character(0)
for (GE in GEs) for (arr in names(arrays)) {
  for (obj in c(paste0(GE, "_SNP", arrays[[arr]], "_matPedigree_AllChrs"), paste0(GE, "_SNP", arr, "_PhasedHaplotypes_matPed"))) {
    if (!exists(obj)) missing_in <- c(missing_in, obj)
  }
}
if (length(missing_in) > 0) stop("Not in the step-4 workspace: ", paste(missing_in, collapse = ", "))

#####################################################################################
#**** Maps and reconstructed pedigree (as in the main step 5) ****
#####################################################################################
NoGE_map_2k <- read.table("Data/Sim_NoGE/SNP_4_NoGE_QC_ACformat.map")
WithGE_map_2k <- read.table("Data/Sim_WithGE/SNP_4_WithGE_QC_ACformat.map")
NoGE_map_50k <- read.table("Data/Sim_NoGE/SNP_5_NoGE_QC_ACformat.map")
WithGE_map_50k <- read.table("Data/Sim_WithGE/SNP_5_WithGE_QC_ACformat.map")

# Route 1 uses only workers with an assigned sire
for (GE in GEs) for (arr in names(arrays)) {
  rec <- read.table(paste0("Outputs/AlphaAssign/Alpha_pedigree_", arr, "_", GE, ".txt"))
  names(rec) <- c("id", "sire", "dam")
  assign(paste0("Rec_pedigree_", arr, "_", GE), rec)
  assign(paste0("Rec_pedigree_", arr, "_", GE, "_filtered"), rec[rec$sire != 0, ])
}

#####################################################################################
#**** matPed haplotypes per ID, rebuilt to include the DPCs ****
#####################################################################################
print("Rebuilding the matPed haplotype objects with the reconstructed-pedigree IDs")
for (GE in GEs) for (arr in names(arrays)) {
  n <- arrays[[arr]]
  obj <- paste0(GE, "_SNP", arr, "_PhasedHaplotypes_matPed")
  haps <- Haplotype_using_pedigree(GenErr = GE, n = n, ped_recon = TRUE,
                                   pedigree_name = paste0("Outputs/AlphaAssign/Alpha_pedigree_", arr, "_", GE, ".txt"),
                                   haplo_name = paste0(GE, "_SNP", n, "_matPedigree_AllChrs"))

  # Every ID Route 1 uses must have exactly two haplotypes (the route function finds them by ID)
  rec_f <- get(paste0("Rec_pedigree_", arr, "_", GE, "_filtered"))
  needed <- setdiff(unique(as.character(c(rec_f$id, rec_f$sire, rec_f$dam))), "0")
  hap_ids <- sapply(strsplit(rownames(haps), "_"), `[`, 1)
  n_haps <- table(hap_ids)[needed]
  if (any(is.na(n_haps)) || any(n_haps != 2)) {
    stop(GE, " ", arr, ": IDs without exactly two matPed haplotypes: ",
         paste(needed[is.na(n_haps) | n_haps != 2], collapse = ", "))
  }

  # Same matPed Beagle output, so IDs already in the step-4 object must have identical rows
  old <- get(obj)
  if (!all(rownames(old) %in% rownames(haps)) ||
      !identical(old, haps[rownames(old), , drop = FALSE])) {
    stop(obj, ": rebuilt haplotypes differ from the step-4 object for the IDs it already has")
  }
  print(paste0(obj, ": step-4 ", length(unique(sapply(strsplit(rownames(old), "_"), `[`, 1))), " IDs -> rebuilt ",
               length(unique(hap_ids)), " IDs x ", ncol(haps), " markers (shared rows identical)"))
  assign(obj, haps)
}

outFile <- paste0(repDir, "/Pipeline/5_Haplotype_ParentAssignments_matPed_Route1.RData")
save_matR1 <- function() {
  objs <- c(paste0(rep(GEs, each = 2), "_SNP", names(arrays), "_PhasedHaplotypes_matPed"),
            paste0("Rec_pedigree_", rep(names(arrays), 2), "_", rep(GEs, each = 2), "_filtered"),
            grep("^Route1_.*_matPed$", ls(envir = globalenv()), value = TRUE))
  save(list = objs, file = outFile, envir = globalenv())
  print(paste("Saved", length(objs), "objects to", outFile))
}

#####################################################################################
#** Route 1 on matPed: reconstructed pedigree (dam + sire) for the assignment **
#####################################################################################
print("Route1 matPed (matPed phasing, reconstructed pedigree for the assignment)")
for (arr in names(arrays)) for (GE in GEs) {
  print(paste(Sys.time(), "Route1 matPed", GE, arr))
  assign(paste0("Route1_", GE, "_SNP", arr, "_matPed"),
         Route1_flipping(perfect_haplotypes = FALSE,
                         pedigree = get(paste0("Rec_pedigree_", arr, "_", GE, "_filtered")),
                         method = "power_mean", Data_type = paste0(GE, "_SNP", arr), phasing = "matPed"))
  save_matR1()  # checkpoint after every condition
}

print(paste(Sys.time(), "Done"))
