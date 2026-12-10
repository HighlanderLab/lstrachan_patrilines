#################################################################################

# Prepare and run Sequoia pedigree reconstruction software
rm(list = ls())

#library(Eagle)
library(tidyr)
library(dplyr)
library(sequoia)


args = commandArgs(trailingOnly=TRUE)
workingDir = args[1]
softwareDir = args[2]
pathToPlink <- softwareDir
pathToBeagle <- softwareDir


# Set working directory
setwd(paste0(workingDir, "/Real_data/"))
#################################################################################


# ******* LIFE HISTORY *****************
pedigree_file <- read.csv("Data/Real_Data_pedigree.csv")
samples <- read.csv("Data/SNP_samples_2022.csv")  # written by step 1 (same content as the raw file; was the copy at the top of Real_data/)
colnames(pedigree_file) <- c("id", "sire", "dam")

#Life History - need ID, Sex, BirthYear in a csv file 
workers <- pedigree_file |> filter(id %in% samples$snp_id[samples$biotype == "worker"])
Workers <- data.frame(ID = workers$id ,
                      Sex = rep(1, length(workers$id)),
                      BirthYear = rep(2024, length(workers$id)))

#make the parents birth year the year after offspring 
mothers <- pedigree_file |> filter(id %in% samples$snp_id[samples$biotype == "queen"])
Mothers <- data.frame(ID = unique(mothers$id),
                      Sex = rep(1, length(unique(mothers$id))),
                      BirthYear = rep(2023, length(unique(mothers$id))))


# DPCs are coded as males (Sex = 2) so that Sequoia considers them as sires, as in the sim
# (Sequoia only takes Sex 2 = male or 3 = unknown as sires). The DPC queen stands in for the drone
# father: the drone is a recombinant half of her genome, so worker-DPC is a parent-offspring relation.
dpcs <- pedigree_file |> filter(id %in% samples$snp_id[samples$biotype == "dpc"])
Dpcs <- data.frame(ID = unique(dpcs$id),
                      Sex = rep(2, length(unique(dpcs$id))),
                      BirthYear = rep(2023, length(unique(dpcs$id))))

LifeHistory <- rbind(Mothers, Dpcs, Workers)

dir.create("Data/Sequoia", showWarnings = F)
write.table(LifeHistory, file = "Data/Sequoia/LifeHistory_Real.csv", sep = ",", quote = F, col.names = T, row.names = F)

# No known dpqs 

# •••••••• RUN SEQUOIA ••••••••••••••••••••••••

# Same genotypes as AlphaAssign (and KING): Slov_fM_QC, 0/1/2 with missing = 9, written by
# ped_to_raw() in 2_AlphaAssign_realData.R (as in the sim, where Sequoia reads AlphaAssign's file).
# Previously the Beagle-prepared Slov_fM_QC_ACformat_sorted_biallelic_noDupPos.raw (14 markers fewer).
if (!file.exists("Data/Slov_fM_QC.raw")) stop("Data/Slov_fM_QC.raw not found - run 2_AlphaAssign_realData.R first")
AlphaPed <- read.table("Data/Slov_fM_QC.raw", header=TRUE)
AlphaGeno <- AlphaPed[,7:ncol(AlphaPed)]
AlphaGeno[AlphaGeno == 9] <- NA  # missing; Sequoia recodes NA to -9
AlphaGeno <- as.matrix(AlphaGeno)
rownames(AlphaGeno) <- gsub("AMEL_", "", AlphaPed$IID)

print("Run sequoia")
start = as.POSIXct(Sys.time())
SequoiaOutPut <- sequoia(GenoM = AlphaGeno, 
  LifeHistData = LifeHistory, 
  Module = "par", Plot = TRUE)  # same as the sim: parentage among genotyped candidates, default Err (1e-4 = simulated error rate)
end = as.POSIXct(Sys.time())

timing <- data.frame( Software = "Sequoia", Rep = "Real", 
                  start = start, end = end,
                time = difftime(end, start, units = "mins"))
                
                
dir.create("Outputs/Sequoia", showWarnings = F)
save(SequoiaOutPut, file = "Outputs/Sequoia/Real.Rdata")
write.csv(timing, "Outputs/Sequoia/Timing.csv", quote = FALSE, row.names = FALSE)



load(paste0(workingDir, "/Real_data/Outputs/Sequoia/Real.Rdata"))
pedigree <- read.csv(paste0(workingDir, "/Real_data/Data/Real_Data_pedigree.csv"))[, c("ID", "MID", "FID")]
colnames(pedigree) <- c("id", "dam", "sire") 

PC_par <- PedCompare(Ped1 = pedigree,
                    Ped2 = SequoiaOutPut$PedigreePar)
    
mergedPed <- PC_par[["MergedPed"]]
nCorrect_dams <- sum(PC_par[["MergedPed"]][["dam.class"]] == "Match")
nMismatch <- sum((mergedPed$sire.class == "Match" & mergedPed$dam.class != "Match" ))
# Count genotyped workers only (as AlphaAssign and KING)
worker_ids_geno <- Workers$ID[Workers$ID %in% rownames(AlphaGeno)]
nSires_assigned <- sum(!is.na(SequoiaOutPut$PedigreePar$sire) & SequoiaOutPut$PedigreePar$id %in% worker_ids_geno)

Real_SequoiaTable <- data.frame(Test = "Real",
                           nOffspring = length(worker_ids_geno),
                           SNP_group = 4,
                           nSires_assigned = nSires_assigned,
                           nCorrect_sires = NA,
                           nCorrect_dam = nCorrect_dams,
                           nDamSireMismatch = nMismatch,
                           Software = "Sequoia")


write.csv(Real_SequoiaTable, "Outputs/Sequoia/Real_SequoiaTable.csv", quote=F, row.names=F)

