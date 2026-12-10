
library(dplyr)  # filter()/select() in the real-data part (without it, stats::filter was used)
args = commandArgs(trailingOnly=TRUE)
Rep = args[1]
workingDir = args[2]
softwareDir = args[3]
pathToPlink <- softwareDir
pathToBeagle <- softwareDir

repDir = paste0(workingDir, "/SimRep", Rep, "/")

# Set working directory
setwd(repDir)

colony_summary <- data.frame()

for (n in 1:5) {
  for (method in c("NoGE", "WithGE")) {
    if (file.exists(paste0(repDir, "/Data/Colony/", method, "_SNP", n, ".PairwisePaternity"))) {
      paternity <- read.csv(paste0(repDir, "/Data/Colony/", method, "_SNP", n, ".PairwisePaternity"))
      maternity <- read.csv(paste0(repDir, "/Data/Colony/", method, "_SNP", n, ".PairwiseMaternity"))

      Known_Dpc <- read.csv(paste0("Data/Sequoia/Known_Dpc_simulated_", method, "_SNP", n, ".csv"))
      colnames(Known_Dpc) <- c("OffspringID", "Mother", "CandidateID")

      merged_df <- merge(paternity, Known_Dpc, by="OffspringID", suffixes=c("_sim", "_known"))
      nCorrectSires <- merged_df$CandidateID_sim == merged_df$CandidateID_known

      colony_summary <- rbind(colony_summary, 
        data.frame(Rep = Rep, 
          Method = method, 
          SNP = n, 
          nOffspring = nrow(maternity),
          nAssigned_Sires = nrow(paternity),
          nCorrect_Sires = sum(nCorrectSires)))
        }
    }
}

write.csv(colony_summary, file = paste0(repDir, "/Outputs/Colony/Colony_summary.csv"), quote=FALSE, row.names = FALSE)



# Set working directory
setwd(paste0(workingDir, "/Real_data/"))
samples <- read.csv("Data/SNP_samples_2022.csv")  # written by real step 1 (same content as the top-level copy)

if (file.exists("Data/Colony/Real_data.PairwisePaternity")) {
  paternity <- read.csv("Data/Colony/Real_data.PairwisePaternity")
  paternity <- paternity |> filter(OffspringID %in% samples$snp_id[samples$biotype == "worker"])
  maternity <- read.csv("Data/Colony/Real_data.PairwiseMaternity")
  maternity <- maternity |> filter(OffspringID %in% samples$snp_id[samples$biotype == "worker"])


  pedigree = read.csv("Data/Real_Data_pedigree.csv")
  maternity <- merge(pedigree, maternity, by.x = "ID", by.y = "OffspringID")
  table(maternity$Confidence)
  table(maternity$MID == maternity$CandidateID)
  pedCompare <- merge(pedigree, maternity |> select(ID, CandidateID), by = "ID")  # maternity was merged with the pedigree above, so its offspring column is ID
  table(pedCompare$MID == pedCompare$CandidateID)
  table(paternity$Confidence)
  
  colony_summary_real <- data.frame(Rep = "Real_data", 
      Method = "Real_data", 
      SNP = "Real", 
      nOffspring = nrow(maternity),
      nAssigned_Sires = nrow(paternity))
    }


write.csv(colony_summary_real, file = "Outputs/Colony/Colony_summary.csv", quote=FALSE, row.names = FALSE)


if (file.exists("Data/Colony_inbreeding/Real_data_inbreeding.PairwisePaternity")) {
  paternity <- read.csv("Data/Colony_inbreeding/Real_data_inbreeding.PairwisePaternity")
  maternity <- read.csv("Data/Colony_inbreeding/Real_data_inbreeding.PairwiseMaternity")

  pedigree = read.csv("Data/Real_Data_pedigree.csv")
  pedCompare <- merge(pedigree, maternity |> select(OffspringID, CandidateID), by.x="ID", by.y = "OffspringID")
  table(pedCompare$MID == pedCompare$CandidateID)
  
  table(paternity$Confidence)
  table(maternity$Confidence)

  colony_summary_real_inbreeding <- data.frame(Rep = "Real_data", 
      Method = "Real_data", 
      SNP = "Real", 
      nOffspring = nrow(maternity),
      nAssigned_Sires = nrow(paternity))
    }


write.csv(colony_summary_real_inbreeding, file = "Outputs/Colony_inbreeding/Colony_summary.csv", quote=FALSE, row.names = FALSE)

