#################################################################################

# Prepare file for Colony pedigree reconstruction software

#################################################################################
# SNP5 (50k) only, FULL LIKELIHOOD. Decided 2026-12-04 (user): run SNP5 full likelihood WITHOUT inbreeding, in
# addition to (not instead of) the pairwise SNP5 run (2-2_Colony_simData_pairwise.R -> Data/Colony, same settings
# as SNP1-4, which is what 2-2_Colony_process_output.R reads). This script therefore writes to its own folder
# (default Data/Colony_FL_noInbreeding) and refuses Data/Colony. All other settings are as in SNP1-4
# (2-2_Colony_simData.R: polygamy for both sexes, known mothers + maternal exclusions, run length 2, ...);
# only inbreeding differs (0 here, 1 in SNP1-4) -> report the difference.
# Runtime unknown: with inbreeding + polygamy, NoGE SNP5 ran > 160 h in every replicate without finishing
# (11-23 to 11-30); in July (inbreeding + female monogamy) it took ~6 h NoGE / ~61 h WithGE (rep 1).
# Colony writes <method>_SNP5.PairwisePaternity in its first minutes, the full-likelihood results
# (.BestConfig, .Paternity, ...) at the end.
#
# Usage: Rscript 2-2_Colony_simData_SNP5.R <Rep> <workingDir> <softwareDir> [NoGE|WithGE|both] [inbreeding] [outDir]
#   method      NoGE, WithGE or both (default both, one after the other), so NoGE and WithGE can be separate jobs
#   inbreeding  0 or 1 (default 0)
#   outDir      folder for the .dat, Colony's output and Timing5.csv, relative to SimRep<Rep>
#               (default Data/Colony_FL_noInbreeding; Data/Colony is refused)
# Before each run that data set's previous results (<method>_SNP5.* in outDir) and its row in <outDir>/Timing5.csv
# are removed, so a run that fails or is stopped cannot leave old results looking like new ones; the script stops
# if Colony fails or writes no BestConfig.
rm(list = ls())


args = commandArgs(trailingOnly=TRUE)
Rep = args[1]
workingDir = args[2]
softwareDir = args[3]
methods <- if (length(args) >= 4 && args[4] != "both") args[4] else c("NoGE", "WithGE")
if (!all(methods %in% c("NoGE", "WithGE"))) stop("4th argument must be NoGE, WithGE or both, not '", args[4], "'")
inbreeding <- if (length(args) >= 5) as.integer(args[5]) else 0L   # written into the .dat file below (SNP1-4: 1)
if (!inbreeding %in% c(0L, 1L)) stop("5th argument (inbreeding) must be 0 or 1, not '", args[5], "'")
outDir <- if (length(args) >= 6) args[6] else "Data/Colony_FL_noInbreeding"
if (sub("/+$", "", outDir) == "Data/Colony") {
  stop("Data/Colony holds the pairwise SNP5 run (read by 2-2_Colony_process_output.R); use another outDir")
}
pathToPlink <- softwareDir
pathToBeagle <- softwareDir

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

# <outDir>/Timing5.csv holds one row per data set; NoGE and WithGE may run as separate jobs, so each job only
# replaces its own row (same columns as Outputs/Colony/Timing5.csv, which belongs to the pairwise SNP5 run)
timing_file <- paste0(repDir, "/", outDir, "/Timing5.csv")
set_timing <- function(method, n, row = NULL) {
  # (a new outDir has no Timing5.csv yet: nothing to read, and nothing to write until a run has finished)
  old <- if (file.exists(timing_file) && file.size(timing_file) > 0) read.csv(timing_file, colClasses = "character") else NULL
  if (!is.null(old)) old <- old[!(old$Method == method & old$SNP_group == as.character(n)), , drop = FALSE]
  new <- rbind(old, row)
  if (is.null(new)) return(invisible(NULL))
  write.csv(new, timing_file, quote = FALSE, row.names = FALSE)
}
#****** 1. SIMULATED *******************************************************

#Setting up the input files *****************



#Genotypes 
# •• NO GE ••
for (method in methods) {
  for (n in c(5)) {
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
    2           ! 2/1=Dioecious/Monoecious species")
    cat(paste0("
    ", inbreeding, "           ! 0/1=No inbreeding/inbreeding"))
    cat("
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
    1           ! Analysis method = Full-likelihood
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
    # Remove this data set's previous results (<method>_SNP<n>.*, incl. the July ones) and timing row first
    out_prefix <- paste0(method, "_SNP", n)
    old_out <- list.files(pattern = paste0("^", out_prefix, "\\."))
    print(paste("Removing", length(old_out), "old", out_prefix, "result files in", outDir))
    file.remove(old_out)
    set_timing(method, n)
    # Own copy of the binary per data set: NoGE and WithGE jobs run in the same folder, and copying over a
    # binary that the other job is running fails ("Text file busy")
    exe <- paste0("colony2s_", out_prefix, ".out")
    if (!file.copy(paste0(softwareDir, "/colony/colony2s.ifort.out"), exe, overwrite = TRUE)) stop("Could not copy the Colony binary")
    Sys.chmod(exe, mode = "0755")
    cmd = paste0("./", exe, " IFN:colony2_SNP", n, "_", method, ".dat")
    print(paste(Sys.time(), "Running Colony:", cmd, "(inbreeding =", inbreeding, ")"))
    start = as.POSIXct(Sys.time())
    status <- system(cmd)
    end = as.POSIXct(Sys.time())
    file.remove(exe)
    if (status != 0 || !file.exists(paste0(out_prefix, ".BestConfig"))) {
      stop("Colony failed or did not finish for ", out_prefix, " (exit status ", status, "; no ", out_prefix, ".BestConfig)")
    }
    set_timing(method, n, data.frame(Method = method, SNP_group = n, Software = "Colony", Rep = Rep,
                                     Start = as.numeric(start), End = as.numeric(end),
                                     Time = as.numeric(difftime(end, start, units = "mins"))))
    print(paste(Sys.time(), out_prefix, "done in", round(as.numeric(difftime(end, start, units = "hours")), 1), "h"))
  }
}

#cmd = paste0(softwareDir, "/colony/colony2s.ifort.out IFN:Data/Colony/colony2_SNP", n, "_", method, ".dat")
#system(cmd)

# setwd(paste0(repDir, "/Data/Colony"))
# system(paste0("cp ", softwareDir, "/colony/* ."))
# system("ls *dat > Infiles_list.txt")
# system("mpirun -n 4 ./ColonyBatchRun_new.out  colony2s.ifort.out Infiles_list.txt")
