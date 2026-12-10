#################################################################################

# Prepare file for Colony pedigree reconstruction software

#################################################################################
rm(list = ls())


args = commandArgs(trailingOnly=TRUE)
workingDir = args[1]
softwareDir = args[2]
# Optional 3rd argument (added 2026-12-10):
#   FL  (default) full likelihood into Data/Colony, time in Outputs/Colony/Timing.csv. Colony writes
#       Real_data.PairwisePaternity in the first minutes of this run; that file is what
#       2-2_Colony_process_output.R reads (the reported results).
#   PLS pairwise likelihood only, into Data/Colony_PLS, time in Outputs/Colony/Timing_pairwise.csv, to record
#       Colony's pairwise runtime as for the simulated data (2-2_Colony_simData_pairwise.R). Same settings.
mode <- if (length(args) >= 3) args[3] else "FL"
if (!mode %in% c("FL", "PLS")) stop("3rd argument must be FL or PLS, not '", mode, "'")
colonyDir <- if (mode == "PLS") "Data/Colony_PLS" else "Data/Colony"
pathToPlink <- softwareDir
pathToBeagle <- softwareDir

repDir = paste0(workingDir, "/Real_data/")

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

dir.create(colonyDir, showWarnings = F)
dir.create("Outputs/Colony", showWarnings = F)


pedigree_file <- read.csv("Data/Real_Data_pedigree.csv")
samples <- read.csv("Data/SNP_samples_2022.csv")  # written by step 1 (same content as the raw file; was the copy at the top of Real_data/)
worker_ids <- pedigree_file$ID[pedigree_file$ID %in% samples$snp_id[samples$biotype == "worker"]]

queen_ids <- pedigree_file$ID[pedigree_file$ID %in% samples$snp_id[samples$biotype == "queen"]]
dpc_ids <- pedigree_file$ID[pedigree_file$ID %in% samples$snp_id[samples$biotype == "dpc"]]

print("Preparing the data")
Genotypes <- read.table(paste0("Data/Slov_fM_QC.ped"))
# If a queen has been removed in the QC, remove the workers as well

Worker_genotypes <- Genotypes[Genotypes$V2 %in% worker_ids,]
Worker_genotypes <- Worker_genotypes[, c(2, 7:ncol(Worker_genotypes))]
Worker_genotypes[Worker_genotypes == 0] <- -9

Queen_genotypes <- Genotypes[Genotypes$V2 %in% queen_ids,]
Queen_genotypes <- Queen_genotypes[, c(2, 7:ncol(Queen_genotypes))]
Queen_genotypes[Queen_genotypes == 0] <- -9


Dpc_genotypes <- Genotypes[Genotypes$V2 %in% dpc_ids,]
Dpc_genotypes <- Dpc_genotypes[, c(2, 7:ncol(Dpc_genotypes))]
Dpc_genotypes[Dpc_genotypes == 0] <- -9
      
pedigree_file <- pedigree_file[pedigree_file$ID %in% Genotypes$V2,]
pedigree_file <- pedigree_file[pedigree_file$MID != 0,]
#Known Mothers 
Known_Mothers <- data.frame(worker_id = pedigree_file$ID[pedigree_file$ID %in% Genotypes$V2],
                            mother_id = pedigree_file$MID[pedigree_file$MID %in% Genotypes$V2])
excluded_mother <- create_excluded_mothers(Known_Mothers)
excluded_siblings <- create_excluded_siblings(Known_Mothers)

nLoci = (ncol(Worker_genotypes)-1) / 2

print("Writing out the dat file")

sink(paste0(colonyDir, "/colony2.dat"))
cat(paste0("'Real_data'   !Dataset name"))
cat("\n")
cat(paste0("'Real_data'   !Output file name"))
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
0           ! non-Windows version")
cat("\n")
cat(if (mode == "PLS") "0           ! Analysis method: 0/1/2 = pairwise-likelihood score (PLS)/full likelihood/FL-PLS combined" else
      "1           ! Analysis method = Full-likelihood")
cat("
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
setwd(paste0(repDir, "/", colonyDir))
system(paste0("cp ", softwareDir, "/colony/colony2s.ifort.out ."))
cmd = paste0("./colony2s.ifort.out IFN:colony2.dat")
# Remove the previous run's results (Real_data.*) first, so that a run that fails or is stopped
# cannot leave old results (e.g. a July BestConfig) looking like new ones
file.remove(list.files(pattern = "^Real_data\\."))
start = as.POSIXct(Sys.time())
status <- system(cmd)
end = as.POSIXct(Sys.time())
result_file <- if (mode == "PLS") "Real_data.PairwisePaternity" else "Real_data.BestConfig"
if (status != 0 || !file.exists(result_file)) {
  stop("Colony failed or did not finish (exit status ", status, "; no ", result_file, ")")
}

timing <- data.frame( Software = "Colony", Rep = "Real", 
                  start = start, end = end,
                time = difftime(end, start, units = "mins"))


write.csv(timing, paste0(repDir, "/Outputs/Colony/", if (mode == "PLS") "Timing_pairwise.csv" else "Timing.csv"), quote=F, row.names=F)


#cmd = paste0(softwareDir, "/colony/colony2s.ifort.out IFN:Data/Colony/colony2_SNP", n, "_", method, ".dat")
#system(cmd)

# setwd(paste0(repDir, "/Data/Colony"))
# system(paste0("cp ", softwareDir, "/colony/* ."))
# system("ls *dat > Infiles_list.txt")
# system("mpirun -n 4 ./ColonyBatchRun_new.out  colony2s.ifort.out Infiles_list.txt")
