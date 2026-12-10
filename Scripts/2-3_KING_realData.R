#******************************************************************************
# Running and analysing KING pedigree reconstruction software - REAL DATA
#******************************************************************************
rm(list = ls())

args = commandArgs(trailingOnly=TRUE)
workingDir = args[1]
softwareDir = args[2]
pathToPlink <- softwareDir
pathToBeagle <- softwareDir


# Set working directory
setwd(paste0(workingDir, "/Real_data/"))


library(ggplot2)
samples <- read.csv("Data/SNP_samples_2022.csv")
dpc_ids <- samples$snp_id[samples$biotype == "dpc"]
worker_ids <- samples$snp_id[samples$biotype == "worker"]

dir.create("Outputs/KING", showWarnings = F)
start = as.POSIXct(Sys.time())
system(paste0(pathToPlink,"/plink2 --bfile Data/Slov_fM_QC --make-king-table --out Outputs/KING/Real_KINGoutput")) 
end = as.POSIXct(Sys.time())

timing <- data.frame( Software = "KING", Rep = "Real", 
                  start = start, end = end,
                time = difftime(end, start, units = "mins"))
write.csv(timing, "Outputs/KING/Timing.csv", quote = FALSE, row.names = FALSE)


#process the output file kin.0
Real_KINGoutput <- read.table("Outputs/KING/Real_KINGoutput.kin0")
Real_KINGoutput$Test <- "Real"
colnames(Real_KINGoutput) <- c("FID1","IID1",	"FID2",	"IID2",	"NSNP",	"HETHET",	"IBS0",	"KINSHIP", "Test")

length(unique(c(Real_KINGoutput$IID1, Real_KINGoutput$IID2)))
nOffspring <- sum(unique(c(Real_KINGoutput$IID1, Real_KINGoutput$IID2)) %in% worker_ids)

plot_ibs0_kinship <- function(data) {
  # Check if the necessary columns are present in the dataframe
  if (!all(c("IBS0", "KINSHIP") %in% colnames(data))) {
    stop("Dataframe must contain 'IBS0' and 'KINSHIP' columns.")
  }
  
  # Create the scatter plot using ggplot2
  p <- ggplot(data, aes(x = KINSHIP, y = IBS0)) +
    geom_point() +
    labs(title = "Scatter Plot of IBS0 vs KINSHIP",
         x = "KINSHIP",
         y = "IBS0") +
    theme_minimal() +
    scale_y_continuous(expand = c(0, 0)) # Ensure the y-axis starts at 0
  
  # Print the plot
  print(p)
}

plot_ibs0_kinship(Real_KINGoutput)

# Select those with a Kinship >0.2 to more accuratetly find the fathers and IBS < 0.005
Real_KING_0.2 <- Real_KINGoutput[Real_KINGoutput$KINSHIP >= 0.2 & Real_KINGoutput$IBS0 < 0.005,]
#nsires_assigned <- nrow(Real_KING_0.2)
plot_ibs0_kinship(Real_KING_0.2)


# Keep only worker-DPC pairs

Real_KING_filter <- Real_KING_0.2[(Real_KING_0.2$IID1 %in% worker_ids) & (Real_KING_0.2$IID2 %in% dpc_ids) | (Real_KING_0.2$IID2 %in% worker_ids) & (Real_KING_0.2$IID1 %in% dpc_ids),]
workersWithDPC <- unique(c(Real_KING_filter$IID1[Real_KING_filter$IID1 %in% worker_ids],
                         Real_KING_filter$IID2[Real_KING_filter$IID2 %in% worker_ids]))


write.csv(Real_KING_filter, file = "Outputs/KING/Real_KING_dpcs.csv", quote=F, row.names=F)

# Count workers (same as the sim data): workers with at least one DPC passing the filter, and
# workers matching several DPCs (a worker can be in IID1 or IID2 here)
worker_col <- ifelse(Real_KING_filter$IID1 %in% worker_ids, Real_KING_filter$IID1, Real_KING_filter$IID2)
n_match <- table(worker_col)
ndpcs_assigned <- length(workersWithDPC)
stopifnot(ndpcs_assigned == length(n_match))

df <- data.frame(
  Test = "Real",
  nOffspring = nOffspring,
  nDPQs_assigned = ndpcs_assigned,
  nMulti_DPQ = sum(n_match > 1),
  Multi_perWorker = any(n_match > 1),
  Software = "KING"
)

write.csv(df, file = "Outputs/KING/KING_summary.txt", quote=F, row.names=F)
save.image(file = "Pipeline/KINGoutput.Rdata")
