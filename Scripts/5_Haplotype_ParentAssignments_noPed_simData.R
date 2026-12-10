#######################################################################################################################
#***** Step 5, noPed: haplotype parent-of-origin assignment on haplotypes phased WITHOUT a pedigree *****
#######################################################################################################################
# Same assignment as 5_Haplotype_ParentAssignments_simData.R, but on the Beagle output phased without a pedigree
# (step 3 with noPed). This separates the pedigree given to Beagle from the pedigree used for the assignment:
#   Route 1 noPed = noPed phasing + reconstructed pedigree (dam + sire) for the assignment
#                   (main Route 1 = recPed phasing + the same assignment)
#   Route 2 noPed = noPed phasing + maternal pedigree (dam only) for the assignment
#                   (main Route 2 = matPed phasing + the same assignment)
# Runs on its own after the main step 5 and does not touch its outputs. No SimTrue runs (identical to the main
# step 5's, the true haplotypes don't depend on phasing).
#
# Inputs:
#   Pipeline/4_Converting_PhasedVCF.Rdata              -> <GE>_SNP<n>_noPedigree_AllChrs (step 4 after step 3 with noPed)
#                                                         and Haplotype_using_pedigree() (step-4 functions)
#   Data/worker_pedigree.csv                           -> maternal pedigree (Route 2)
#   Outputs/AlphaAssign/Alpha_pedigree_<arr>_<GE>.txt  -> reconstructed pedigree (Route 1)
#   Data/Sim_<GE>/SNP_<n>_<GE>_QC_ACformat.map         -> marker map
# Output: Pipeline/5_Haplotype_ParentAssignments_noPed.RData with
#   <GE>_SNP<arr>_PhasedHaplotypes_noPed   noPed haplotypes per ID, built like the step-4 *_PhasedHaplotypes_* objects
#   Route1_<GE>_SNP<arr>_noPed             same structure as Route1_<GE>_SNP<arr> (results_flipped etc.)
#   Route2_<GE>_SNP<arr>_noPed             same structure as Route2_<GE>_SNP<arr> (phased_results_flipped etc.)
#   Rec_pedigree_<arr>_<GE>_filtered, Worker_pedigree, Worker_pedigree_matPed   the pedigrees used
# The output is saved after every condition, so finished conditions are kept if the job stops.
#
# Usage: Rscript 5_Haplotype_ParentAssignments_noPed_simData.R <Rep> <workingDir> <softwareDir> [routes]
#   routes = "both" (default): Route 1 and Route 2
#   routes = "Route2": Route 2 only; Route 1 is taken from the existing output file, which must hold all four
#            Route1_*_noPed objects (stops otherwise). The rebuilt noPed haplotypes and reconstructed pedigrees
#            must be identical to the saved ones, so the saved Route 1 results match the inputs (stops otherwise).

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

args_noPed <- commandArgs(trailingOnly = TRUE)
if (length(args_noPed) < 3) stop("Usage: Rscript 5_Haplotype_ParentAssignments_noPed_simData.R <Rep> <workingDir> <softwareDir> [both|Route2]")
run_routes <- if (length(args_noPed) >= 4) args_noPed[4] else "both"
if (!run_routes %in% c("both", "Route2")) stop("routes must be 'both' or 'Route2', not '", run_routes, "'")

source(paste0(args_noPed[2], "/Scripts/5_Haplotype_ParentAssignments_functions.R"))

# Step-4 workspace, loaded after the step-5 functions as in the main step 5 (so shared helper functions,
# convert_genotypes and order_by_prefix, are the same versions). It also restores step 4's own Rep/paths,
# so they are set again from this script's arguments afterwards.
setwd(paste0(args_noPed[2], "/SimRep", args_noPed[1], "/"))
print("Loading Pipeline/4_Converting_PhasedVCF.Rdata")
load("Pipeline/4_Converting_PhasedVCF.Rdata")

Rep <- args_noPed[1]
workingDir <- args_noPed[2]
softwareDir <- args_noPed[3]
run_routes <- if (length(args_noPed) >= 4) args_noPed[4] else "both"
repDir <- paste0(workingDir, "/SimRep", Rep, "/")
setwd(repDir)
print(paste("Rep", Rep, "- routes:", run_routes))

if (!exists("Haplotype_using_pedigree")) {
  source(paste0(workingDir, "/Scripts/4_Converting_PhasedVCF_functions.R"))
}

GEs <- c("NoGE", "WithGE")
arrays <- c("2k" = "4", "50k" = "5")

missing_noPed <- character(0)
for (GE in GEs) for (arr in names(arrays)) {
  obj <- paste0(GE, "_SNP", arrays[[arr]], "_noPedigree_AllChrs")
  if (!exists(obj)) missing_noPed <- c(missing_noPed, obj)
}
if (length(missing_noPed) > 0) {
  stop("Not in the step-4 workspace: ", paste(missing_noPed, collapse = ", "),
       " -> run step 3 with noPed and then step 4 first")
}

#####################################################################################
#**** Maps and pedigrees (as in the main step 5) ****
#####################################################################################
NoGE_map_2k <- read.table("Data/Sim_NoGE/SNP_4_NoGE_QC_ACformat.map")
WithGE_map_2k <- read.table("Data/Sim_WithGE/SNP_4_WithGE_QC_ACformat.map")
NoGE_map_50k <- read.table("Data/Sim_NoGE/SNP_5_NoGE_QC_ACformat.map")
WithGE_map_50k <- read.table("Data/Sim_WithGE/SNP_5_WithGE_QC_ACformat.map")

# Maternal pedigree (Route 2 ignores the sire, so it is set to 0)
Worker_pedigree <- read.csv("Data/worker_pedigree.csv")
Worker_pedigree <- Worker_pedigree[, c("id", "dpc", "mother")]
Worker_pedigree_matPed <- Worker_pedigree
Worker_pedigree_matPed$dpc <- 0

# Reconstructed pedigree (Route 1 uses only workers with an assigned sire)
for (GE in GEs) for (arr in names(arrays)) {
  rec <- read.table(paste0("Outputs/AlphaAssign/Alpha_pedigree_", arr, "_", GE, ".txt"))
  names(rec) <- c("id", "sire", "dam")
  assign(paste0("Rec_pedigree_", arr, "_", GE), rec)
  assign(paste0("Rec_pedigree_", arr, "_", GE, "_filtered"), rec[rec$sire != 0, ])
}

#####################################################################################
#**** noPed haplotypes per ID (like the step-4 *_PhasedHaplotypes_* objects) ****
#####################################################################################
# Built with the step-4 function from the noPed Beagle output. The reconstructed-pedigree file only decides
# which IDs are taken (workers, their mothers and the assigned DPCs); it covers every ID either route needs,
# which is checked below.
print("Building the noPed haplotype objects")
for (GE in GEs) for (arr in names(arrays)) {
  n <- arrays[[arr]]
  haps <- Haplotype_using_pedigree(GenErr = GE, n = n, ped_recon = TRUE,
                                   pedigree_name = paste0("Outputs/AlphaAssign/Alpha_pedigree_", arr, "_", GE, ".txt"),
                                   haplo_name = paste0(GE, "_SNP", n, "_noPedigree_AllChrs"))

  # Every ID used by Route 1 or Route 2 must have exactly two haplotypes (the route functions find them by ID)
  rec_f <- get(paste0("Rec_pedigree_", arr, "_", GE, "_filtered"))
  needed <- unique(as.character(c(Worker_pedigree$id, Worker_pedigree$mother, rec_f$id, rec_f$sire, rec_f$dam)))
  needed <- setdiff(needed, "0")
  hap_ids <- sapply(strsplit(rownames(haps), "_"), `[`, 1)
  n_haps <- table(hap_ids)[needed]
  if (any(is.na(n_haps)) || any(n_haps != 2)) {
    stop(GE, " ", arr, ": IDs without exactly two noPed haplotypes: ",
         paste(needed[is.na(n_haps) | n_haps != 2], collapse = ", "))
  }

  assign(paste0(GE, "_SNP", arr, "_PhasedHaplotypes_noPed"), haps)
  print(paste0(GE, "_SNP", arr, "_PhasedHaplotypes_noPed: ", length(unique(hap_ids)), " IDs x ", ncol(haps), " markers"))
}

outFile <- paste0(repDir, "/Pipeline/5_Haplotype_ParentAssignments_noPed.RData")
save_noPed <- function() {
  objs <- c(paste0(rep(GEs, each = 2), "_SNP", names(arrays), "_PhasedHaplotypes_noPed"),
            paste0("Rec_pedigree_", rep(names(arrays), 2), "_", rep(GEs, each = 2), "_filtered"),
            "Worker_pedigree", "Worker_pedigree_matPed",
            grep("^Route[12]_.*_noPed$", ls(envir = globalenv()), value = TRUE))
  save(list = objs, file = outFile, envir = globalenv())
  print(paste("Saved", length(objs), "objects to", outFile))
}

#####################################################################################
#** Route 1 noPed: reconstructed pedigree (dam + sire) for the assignment **
#####################################################################################
if (run_routes == "Route2") {
  # Route 2 only: take Route 1 from the existing output, after checking it was run on the same inputs
  if (!file.exists(outFile)) stop("routes = Route2, but ", outFile, " does not exist -> run with routes = both")
  prev <- new.env()
  load(outFile, envir = prev)
  r1_objs <- paste0("Route1_", rep(GEs, each = 2), "_SNP", names(arrays), "_noPed")
  missing_r1 <- r1_objs[!sapply(r1_objs, exists, envir = prev, inherits = FALSE)]
  if (length(missing_r1) > 0) {
    stop("routes = Route2, but ", outFile, " lacks ", paste(missing_r1, collapse = ", "), " -> run with routes = both")
  }
  input_objs <- c(paste0(rep(GEs, each = 2), "_SNP", names(arrays), "_PhasedHaplotypes_noPed"),
                  paste0("Rec_pedigree_", rep(names(arrays), 2), "_", rep(GEs, each = 2), "_filtered"))
  for (o in input_objs) {
    if (!exists(o, envir = prev, inherits = FALSE) || !identical(get(o, envir = prev), get(o))) {
      stop(o, " is not the same as when Route 1 was run (", outFile, ") -> run with routes = both")
    }
  }
  for (o in r1_objs) assign(o, get(o, envir = prev))
  rm(prev)
  print(paste("Route1 noPed not rerun: loaded", paste(r1_objs, collapse = ", "), "from", outFile))
} else {
  print("Route1 noPed (noPed phasing, reconstructed pedigree for the assignment)")
  for (arr in names(arrays)) for (GE in GEs) {
    print(paste(Sys.time(), "Route1 noPed", GE, arr))
    assign(paste0("Route1_", GE, "_SNP", arr, "_noPed"),
           Route1_flipping(perfect_haplotypes = FALSE,
                           pedigree = get(paste0("Rec_pedigree_", arr, "_", GE, "_filtered")),
                           method = "power_mean", Data_type = paste0(GE, "_SNP", arr), phasing = "noPed"))
    save_noPed()  # checkpoint after every condition
  }
}

#####################################################################################
#** Route 2 noPed: maternal pedigree (dam only) for the assignment **
#####################################################################################
print("Route2 noPed (noPed phasing, maternal pedigree for the assignment)")
for (arr in names(arrays)) for (GE in GEs) {
  print(paste(Sys.time(), "Route2 noPed", GE, arr))
  assign(paste0("Route2_", GE, "_SNP", arr, "_noPed"),
         Route2_flipping(perfect_haplotypes = FALSE, pedigree = Worker_pedigree_matPed,
                         method = "power_mean", Data_type = paste0(GE, "_SNP", arr), phasing = "noPed"))
  save_noPed()  # checkpoint after every condition
}

print(paste(Sys.time(), "Done"))
