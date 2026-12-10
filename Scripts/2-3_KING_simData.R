#******************************************************************************
# Running and analysing KING pedigree reconstruction software - SIMULATED DATA
#******************************************************************************

rm(list = ls())
library(dplyr)  # transform_output() uses mutate/if_else/transmute and %>%

args = commandArgs(trailingOnly=TRUE)
Rep = args[1]
workingDir = args[2]
softwareDir = args[3]
pathToPlink <- softwareDir
pathToBeagle <- softwareDir

repDir = paste0(workingDir, "/SimRep", Rep, "/")

# Set working directory
setwd(repDir)

worker_pedigree <- read.csv("Data/worker_pedigree.csv")



transform_output  <- function(temp_data, workers) {
  temp_data_new <- temp_data |> 
  mutate(
    swap = IID2 %in% workers & !IID1 %in% workers
  ) %>%
  mutate(
    IID1_new = if_else(swap, IID2, IID1),
    IID2_new = if_else(swap, IID1, IID2),
    
    FID1_new = if_else(swap, FID2, FID1),
    FID2_new = if_else(swap, FID1, FID2)
  ) %>%
  transmute(
    FID1 = FID1_new,
    IID1 = IID1_new,
    FID2 = FID2_new,
    IID2 = IID2_new,
    NSNP,
    HETHET,
    IBS0,
    KINSHIP
  ) %>%
  mutate(
    # final safety check: IID1 must be worker
    valid = IID1 %in% workers
  )
  return(temp_data_new)
}

# •• No GE ••
dir.create("Outputs/KING", showWarnings = F)
timing <- data.frame()

for (n in 1:5){ 
  print("NoGE_SNP", n)
  start = as.POSIXct(Sys.time())
  system(paste0(pathToPlink,"/plink2 --bfile Data/Sim_NoGE/SNP_",n,"_NoGE_QC --make-king-table --out Outputs/KING/NoGE_SNP",n,"_KINGoutput"))
  end = as.POSIXct(Sys.time())
  timing <- rbind(timing, c(method = "NoGE", n = n, 
  Software = "KING", Rep = Rep, 
  start = start, end = end,
  time = difftime(end, start, units = "mins")))

}

# •• With GE ••
for (n in 1:5){ 
  print("WithGE_SNP", n)
  start = as.POSIXct(Sys.time())
  system(paste0(pathToPlink,"/plink2 --bfile Data/Sim_WithGE/SNP_",n,"_WithGE_QC --make-king-table --out Outputs/KING/WithGE_SNP",n,"_KINGoutput"))
  end = as.POSIXct(Sys.time())
  timing <- rbind(timing, c(method = "WithGE", n = n, 
  Software = "KING", Rep = Rep, 
  start = start, end = end,
  time = difftime(end, start, units = "mins")))}

colnames(timing) <- c("Method", "SNP_group", "Software", "Rep", "Start", "End", "Time")
write.csv(timing, paste0(repDir, "/Outputs/KING/Timing.csv"), quote=F, row.names=F)

tests <- c("NoGE", "WithGE")
snp_range <- 1:5 

results_list <- list()

for (t in tests) {
  
  # Construct the specific test directory path
  # This targets "~/Desktop/lstrachan_patrilines/SimRep2/Data/Sim_NoGE/" etc.
  testDir <- paste0(repDir, "/Outputs/KING/")
  
  # Change the working directory to the current test folder
  if (dir.exists(testDir)) {
    setwd(testDir)
    message(paste("Processing directory:", getwd()))
  } else {
    warning(paste("Directory not found, skipping:", testDir))
    next 
  }
  
  for (s in snp_range) {
    
    file_name <- paste0(t, "_SNP", s, "_KINGoutput.kin0")
    
    if (file.exists(file_name)) {
      worker_pedigree <- read.csv(paste0(repDir, "/Data/worker_pedigree.csv"))

      # Read the data
      temp_data <- read.table(file_name, header = FALSE)
      # Select first 8 columns and rename
      temp_data <- temp_data[, 1:8]
      colnames(temp_data) <- c("FID1","IID1", "FID2", "IID2", "NSNP", "HETHET", "IBS0", "KINSHIP")

      # Transform the dataset so that dpcs and dams area always in the second IID2
      ## define worker IDs
      workers <- unique(worker_pedigree$id)
      temp_data <- transform_output(temp_data, workers)
      

      # If a queen is removed, remove her offspring
      dpq_ids <- unique(worker_pedigree$dpc[worker_pedigree$dpc %in% c(temp_data$IID1, temp_data$IID2)])
      removed_queen <- worker_pedigree$mother[!worker_pedigree$mother %in% c(temp_data$IID1, temp_data$IID2)]
      offspring_to_remove <- worker_pedigree$id[worker_pedigree$mother %in% removed_queen]
      worker_pedigree <- worker_pedigree[!worker_pedigree$id %in% offspring_to_remove,]
      temp_data <- temp_data[!temp_data$IID1 %in% offspring_to_remove,]
      temp_data <- temp_data[!temp_data$IID1 %in% offspring_to_remove,]
      worker_ids <- unique(worker_pedigree$id[worker_pedigree$id %in% c(temp_data$IID1, temp_data$IID2)])
      worker_pedigree <- worker_pedigree |> filter(id %in% worker_ids)

      # Filter for Worker (IID1) and Queen/Drone (IID2) relationships
      filtered_WD <- temp_data[temp_data$KINSHIP >= 0.2 & 
                                 temp_data$IBS0 < 0.005 & 
                                 temp_data$IID1 %in% worker_ids & 
                                 temp_data$IID2 %in% dpq_ids, ]
      
      # Count WORKERS, not worker-DPC pairs (same as the real data): a worker is assigned if at least
      # one DPC passes the filter. Workers matching several DPCs are counted in nMulti_DPQ and are not
      # counted as correct (KING does not choose between them). Correct = the single matched DPC is
      # the worker's true DPC.
      n_match <- table(filtered_WD$IID1)
      single_workers <- names(n_match)[n_match == 1]
      single <- filtered_WD[as.character(filtered_WD$IID1) %in% single_workers, ]
      true_dpc <- worker_pedigree$dpc[match(as.character(single$IID1), as.character(worker_pedigree$id))]
      n_assigned <- length(n_match)
      n_correct <- sum(as.character(single$IID2) == as.character(true_dpc), na.rm = TRUE)
      
      # Create the data frame for this iteration
      res_df <- data.frame(
        Test = t,
        SNP_group = s,
        nWorkers = length(worker_ids),
        nDPQs_assigned = n_assigned,
        nMulti_DPQ = sum(n_match > 1),
        Multi_perWorker = any(n_match > 1),
        nDPQs_correct = n_correct,
        pDPQs_correct = ifelse(n_assigned > 0, n_correct / n_assigned * 100, 0),
        Software = "KING",
        stringsAsFactors = FALSE
      )
      
      # Store in list
      results_list[[paste0(t, "_SNP", s)]] <- res_df
      
    } else {
      message(paste("  File not found:", file_name))
    }
  }
}

# Combine all results into one table
final_results_table <- do.call(rbind, results_list)
rownames(final_results_table) <- NULL

write.table(final_results_table, file = "KING_summary.txt", col.names = T, row.names = F)
save.image(file = paste0(repDir, "/Pipeline/KINGoutput.Rdata"))
