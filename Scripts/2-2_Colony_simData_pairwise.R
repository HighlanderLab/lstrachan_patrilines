#################################################################################
# Colony, PAIRWISE-LIKELIHOOD (PLS) mode, simulated data
#################################################################################
# Decided 2026-12-03 (user): Colony results are reported from Colony's pairwise-likelihood paternity
# (<method>_SNP<n>.PairwisePaternity, read by 2-2_Colony_process_output.R). For SNP1-4 these files come from the
# full-likelihood runs of 2-2_Colony_simData.R (Colony writes them in its first minutes). The full-likelihood run
# did not finish for SNP5 (> 160 h with inbreeding), so SNP5 is run here in PLS mode only.
# Settings are the same as in 2-2_Colony_simData.R (inbreeding, polygamy for both sexes, known mothers and
# maternal exclusions, run length 2, ...); only the analysis method differs (0 = PLS instead of 1 = full likelihood).
#
# Usage: Rscript 2-2_Colony_simData_pairwise.R <Rep> <workingDir> <softwareDir> [NoGE|WithGE|both] [snp] [outDir]
#   method  NoGE, WithGE or both (default both, one after the other)
#   snp     SNP group(s), comma-separated, e.g. 1,2,3,4 (default 5)
#   outDir  folder for the .dat and Colony's output, relative to SimRep<Rep> (default Data/Colony, where
#           2-2_Colony_process_output.R reads it). Only SNP5 may be written to Data/Colony (SNP1-4 there are the
#           full-likelihood runs); use another folder for checks, e.g. SNP4 -> Data/Colony_PLS_check to compare
#           with the existing Data/Colony/<method>_SNP4.PairwisePaternity.
#           Data/Colony_PLS: pairwise runs of SNP1-4 to record Colony's pairwise runtime (2026-12-09), since the
#           SNP1-4 times in Timing.csv are of the full-likelihood runs although the results are pairwise.
# Timing: Data/Colony -> Outputs/Colony/Timing5.csv; Data/Colony_PLS -> Outputs/Colony/Timing_pairwise.csv
# (9_Summarise_pedigreeReconstruction.R takes Colony's times from these two); other folders: no timing.
# Before each run, that data set's previous results (<method>_SNP<n>.* in outDir, e.g. the July full-likelihood
# SNP5 files) are removed, and for SNP5 in Data/Colony its row in Outputs/Colony/Timing5.csv; the script stops if
# Colony fails or writes no PairwisePaternity.
#################################################################################
rm(list = ls())

args = commandArgs(trailingOnly=TRUE)
Rep = args[1]
workingDir = args[2]
softwareDir = args[3]
methods <- if (length(args) >= 4 && args[4] != "both") args[4] else c("NoGE", "WithGE")
if (!all(methods %in% c("NoGE", "WithGE"))) stop("4th argument must be NoGE, WithGE or both, not '", args[4], "'")
ns <- if (length(args) >= 5) suppressWarnings(as.integer(strsplit(args[5], ",")[[1]])) else 5L
if (length(ns) == 0 || any(is.na(ns)) || !all(ns %in% 1:5)) stop("5th argument must be SNP group(s) 1-5, comma-separated (e.g. 1,2,3,4)")
outDir <- if (length(args) >= 6) args[6] else "Data/Colony"
if (outDir == "Data/Colony" && any(ns != 5)) {
  stop("SNP1-4 in Data/Colony hold the full-likelihood runs (incl. their PairwisePaternity); write PLS runs of SNP1-4 to another outDir")
}
timing_name <- switch(outDir, "Data/Colony" = "Timing5.csv", "Data/Colony_PLS" = "Timing_pairwise.csv", NA)
write_timing <- !is.na(timing_name)

repDir = paste0(workingDir, "/SimRep", Rep, "/")

# Set working directory
setwd(repDir)

library(Eagle)
library(tidyr)
library(dplyr)

#Excluded siblings - For each worker_id, find the non-siblings and store in result_list
create_excluded_siblings <- function(Known_Mothers) {
  
  # Step 1: Extract unique worker_ids
  unique_worker_ids <- unique(Known_Mothers$worker_id)
  
  # Initialize an empty list to store the result
  result_list <- list()
  
  # Step 2: For each worker_id, find the non-siblings and store in result_list
  for (worker in unique_worker_ids) {
    # Find the mother_id of the current worker
    worker_mother_id <- Known_Mothers$mother_id[Known_Mothers$worker_id == worker]
    
    # Find all workers who do not share the same mother_id
    non_siblings <- Known_Mothers$worker_id[Known_Mothers$mother_id != worker_mother_id]
    
    # Calculate the total number of non-siblings
    total_siblings <- length(non_siblings)
    
    # Store the result in the list
    result_list[[as.character(worker)]] <- c(worker, total_siblings, non_siblings)
  }
  
  # Convert the result_list to a data frame
  maxLength <- max(sapply(result_list, length))
  result_list <- lapply(result_list, FUN = function(x) if (length(x) != maxLength) c(x, rep("", maxLength - length(x))) else (x))
  result_df <- do.call(rbind, result_list)
  result_df <- as.data.frame(result_df)
  
  # Set column names
  colnames(result_df) <- c("worker_id", "total_siblings", paste0("non_sibling", 1:(ncol(result_df)-2)))
  
  return(result_df)
}

#Excluded mothers - For each worker_id, find the non-mothers and store in result_list
create_excluded_mothers <- function(Known_Mothers) {
  
  # Step 1: Extract unique worker_ids and mother_ids
  unique_worker_ids <- unique(Known_Mothers$worker_id)
  unique_mother_ids <- unique(Known_Mothers$mother_id)
  
  # Initialize an empty list to store the result
  result_list <- list()
  
  # Step 2: For each worker_id, find the non-mothers and store in result_list
  for (worker in unique_worker_ids) {
    non_mothers <- unique_mother_ids[!(unique_mother_ids %in% Known_Mothers$mother_id[Known_Mothers$worker_id == worker])]
    total_excluded <- length(non_mothers)
    result_list[[as.character(worker)]] <- c(worker, total_excluded, non_mothers)
  }
  
  # Convert the result_list to a data frame
  # Some lines would have more workers than others due to QC removed workers - pad with NA
  result_df <- do.call(rbind, result_list)
  result_df <- as.data.frame(result_df)
  
  # Set column names
  colnames(result_df) <- c("worker_id", "total_excluded", paste0("non_mother", 1:(ncol(result_df)-2)))
  
  return(result_df)
}

dir.create(outDir, showWarnings = F, recursive = TRUE)
dir.create("Outputs/Colony", showWarnings = F)

# The timing file holds one row per data set x SNP group; each run only replaces its own row
# (columns as read by 9_Summarise_pedigreeReconstruction.R)
timing_file <- paste0(repDir, "/Outputs/Colony/", timing_name)
set_timing <- function(method, n, row = NULL) {
  old <- if (file.exists(timing_file) && file.size(timing_file) > 0) read.csv(timing_file, colClasses = "character") else NULL
  if (!is.null(old)) old <- old[!(old$Method == method & old$SNP_group == as.character(n)), , drop = FALSE]
  new <- rbind(old, row)
  if (is.null(new)) return(invisible(NULL))  # no file yet and nothing to add
  write.csv(new, timing_file, quote = FALSE, row.names = FALSE)
}

for (method in methods) for (n in ns) {
    setwd(repDir)
    pedigree_file <- read.csv("Data/worker_pedigree.csv")
    worker_ids <- unique(pedigree_file$id)
    queen_ids <- unique(pedigree_file$mother)
    dpc_ids <- unique(pedigree_file$dpc)

    print(method)
    print(n)

    print("Preparing the data")
    Genotypes <- read.table(paste0("Data/Sim_", method, "/SNP_",n,"_", method, "_QC.ped"))
    # If a queen has been removed in the QC, remove the workers as well
    removedQueen = unique(pedigree_file$mother[!pedigree_file$mother %in% Genotypes$V2])
    offspring_to_remove = pedigree_file$id[pedigree_file$mother %in% removedQueen]
    Genotypes <- Genotypes[!Genotypes$V2 %in% offspring_to_remove,]

    pedigree_file <- pedigree_file[pedigree_file$id %in% Genotypes$V2, ]
    pedigree_file <- pedigree_file[pedigree_file$mother %in% Genotypes$V2, ]
    pedigree_file <- pedigree_file[pedigree_file$dpc %in% Genotypes$V2, ]

    Worker_genotypes <- Genotypes[Genotypes$V2 %in% worker_ids,]
    Worker_genotypes <- Worker_genotypes[, c(2, 7:ncol(Worker_genotypes))]
    Worker_genotypes[Worker_genotypes == 0] <- -9

    Queen_genotypes <- Genotypes[Genotypes$V2 %in% queen_ids,]
    Queen_genotypes <- Queen_genotypes[, c(2, 7:ncol(Queen_genotypes))]
    Queen_genotypes[Queen_genotypes == 0] <- -9


    Dpc_genotypes <- Genotypes[Genotypes$V2 %in% dpc_ids,]
    Dpc_genotypes <- Dpc_genotypes[, c(2, 7:ncol(Dpc_genotypes))]
    Dpc_genotypes[Dpc_genotypes == 0] <- -9



    #Known Mothers 
    Known_Mothers <- data.frame(worker_id = pedigree_file$id[pedigree_file$id %in% Genotypes$V2],
                                mother_id = pedigree_file$mother[pedigree_file$mother %in% Genotypes$V2])
    excluded_mother <- create_excluded_mothers(Known_Mothers)
    excluded_siblings <- create_excluded_siblings(Known_Mothers)

    nLoci = (ncol(Worker_genotypes)-1) / 2

    print("Writing out the dat file")

    sink(paste0(outDir, "/colony2_SNP", n, "_", method, ".dat"))
    cat(paste0("'", method, "_SNP", n, "'   !Dataset name"))
    cat("\n")
    cat(paste0("'", method, "_SNP", n, "'   !Output file name"))
    cat("\n")
    cat(paste0(nrow(Worker_genotypes), "         ! Number of offspring in the sample"))
    cat("\n")
    cat(paste0(nLoci, "        ! Number of loci / same as genotype markers? (make sure same order is everywhere)"))

    cat("
    123         ! Seed for random number generator (default used)
    1           ! 0/1=Not updating/updating allele frequency
    2           ! 2/1=Dioecious/Monoecious species
    1           ! 0/1=No inbreeding/inbreeding
    0           ! 0/1=Diploid species/HaploDiploid species
    0  0        ! 0/1=Polygamy/Monogamy for males & females
    0           ! 0/1=Clone inference =No/Yes
    1           ! 0/1=Full sibship size scaling =No/Yes
    1 1.0 1.0   ! 0,1,2,3=No,weak,medium,strong sibship size prior; mean paternal; materal sibship size (defaults used)
    0           ! 0/1=Unknown/Known population allele frequency
    1           ! Number of runs
    2           ! Length of run
    0           ! 0/1=Monitor method by Iterate#/Time in second (default)
    100000      ! Monitor interval in Iterate# / in seconds (default)
    0           ! non-Windows version
    0           ! Analysis method: 0/1/2 = pairwise-likelihood score (PLS)/full likelihood/FL-PLS combined
    1           ! 0/1/2/3=low/medium/high/v high Precision for Full-likelihood
    MK@          !Marker names 
    0@           !Marker types, 0/1 = codominant/dominant
    0.1@      !Allelic dropout rate (default)
    0.1@      !false allele rate (default)")
    cat("\n")
    cat("\n")
    write.table(Worker_genotypes,
                row.names = FALSE,
                col.names = FALSE,
                quote = FALSE)

    cat("
    1.0 1.0     !prob. of dad/mum included in the candidates (we definitely know mothers but not all fathers)")
    cat("\n")
    cat("\n")
    cat(paste0(
    nrow(Dpc_genotypes), "   ", nrow(Queen_genotypes), "       !numbers of candidate males & females (this assumes founders which are unrelated and are either parents or unrelated to offspring"))
    cat("\n")
    write.table(Dpc_genotypes,
                row.names = FALSE,
                col.names = FALSE,
                quote = FALSE)
    cat("\n")

    write.table(Queen_genotypes,
                row.names = FALSE,
                col.names = FALSE,
                quote = FALSE)
    cat("\n")
    cat(" ")
    cat("\n")
    cat("
    0   0        !number of known father-offspring; paternity exclusion threshold
    ")
    cat("\n")
    cat(
      paste0(nrow(Worker_genotypes), " 0       !number of known mother-offspring, maternity exclusion threshold (If known maternity is larger than zero, the on each row list a single relationship containing the offpsring ID followed by it's known mother ID)
    "))
    cat("\n")
    write.table(Known_Mothers,
                row.names = FALSE,
                col.names = FALSE,
                quote = FALSE)
    cat("\n")
    cat("
    0            !#known paternal sibship with unknown fathers (we don't know sibling type if fathers are same) 

    0            !#known maternal sibship with unknown mothers (no mothers are unknown)

    0            !#known paternity exclusions 

    ")
    cat("\n")
    cat(paste0(
      nrow(Worker_genotypes), "          !#known maternity exclusions (some candiate females are definitely impossible to be the mother of  a specific offspring) (Offspring ID followed by known NOT mothers' id)
    "))
    write.table(excluded_mother,
                row.names = FALSE,
                col.names = FALSE,
                quote = FALSE)
    cat("\n")
    cat("
    0           !#known paternal sibship exclusions

    ")
    cat("\n")
    cat(paste0(
      nrow(Worker_genotypes), "           !#known maternal sibship exclusions (provide the number of offspring that are known to each has at least one excluded offspring as its maternal sibling) (Exculded this for now becuase it would be suuuupppper long (SEE IF  THIS DATA file works first))
    "))
    write.table(excluded_siblings,
                row.names = FALSE,
                col.names = FALSE,
                quote = FALSE)
    sink()
    setwd(paste0(repDir, "/", outDir))
    # Remove this data set's previous results (<method>_SNP<n>.*, e.g. the July full-likelihood SNP5 files) first
    out_prefix <- paste0(method, "_SNP", n)
    old_out <- list.files(pattern = paste0("^", out_prefix, "\\."))
    print(paste("Removing", length(old_out), "old", out_prefix, "result files in", outDir))
    file.remove(old_out)
    if (write_timing) set_timing(method, n)
    # Own copy of the binary per data set: NoGE and WithGE jobs run in the same folder, and copying over a
    # binary that the other job is running fails ("Text file busy")
    exe <- paste0("colony2s_", out_prefix, ".out")
    if (!file.copy(paste0(softwareDir, "/colony/colony2s.ifort.out"), exe, overwrite = TRUE)) stop("Could not copy the Colony binary")
    Sys.chmod(exe, mode = "0755")
    cmd = paste0("./", exe, " IFN:colony2_SNP", n, "_", method, ".dat")
    print(paste(Sys.time(), "Running Colony (pairwise likelihood):", cmd))
    start = as.POSIXct(Sys.time())
    status <- system(cmd)
    end = as.POSIXct(Sys.time())
    file.remove(exe)
    if (status != 0 || !file.exists(paste0(out_prefix, ".PairwisePaternity"))) {
      stop("Colony failed or did not finish for ", out_prefix, " (exit status ", status, "; no ", out_prefix, ".PairwisePaternity)")
    }
    if (write_timing) {
      set_timing(method, n, data.frame(Method = method, SNP_group = n, Software = "Colony", Rep = Rep,
                                       Start = as.numeric(start), End = as.numeric(end),
                                       Time = as.numeric(difftime(end, start, units = "mins"))))
    }
    print(paste(Sys.time(), out_prefix, "done in", round(as.numeric(difftime(end, start, units = "mins")), 1), "min;",
                nrow(read.csv(paste0(out_prefix, ".PairwisePaternity"))), "offspring in PairwisePaternity"))
}
