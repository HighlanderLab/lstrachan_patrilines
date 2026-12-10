###### Phasing prep #########

rm(list = ls())

library(Eagle)
library(tidyr)
library(dplyr)

args = commandArgs(trailingOnly=TRUE)
workingDir = args[1]
softwareDir = args[2]
realDataDir = args[3]
# Optional 4th argument: keep only markers with MAF > mafFinal in the final data set, with MAF computed over all
# final samples (PLINK --nonfounders). Applied after the standard marker + sample QC below, so the samples are the
# same as without it. Used for the MAF > 0.3 analysis (run in its own working directory). Default: no extra filter.
mafFinal = if (length(args) >= 4) as.numeric(args[4]) else NA
if (length(args) >= 4 && (is.na(mafFinal) || mafFinal < 0 || mafFinal >= 0.5)) stop("4th argument (mafFinal) must be a number in [0, 0.5)")
pathToPlink <- softwareDir

#pathToPlink <- "~/Desktop/PLINK/./"
#workingDir = "~/Desktop/lstrachan_patrilines"
setwd(workingDir)
source("Scripts/AB_to_12.R")
source(paste0(workingDir, "/Scripts/1_PreparingData_functions.R"))


dir.create("Real_data", showWarnings = FALSE)
setwd(paste0(workingDir, "/Real_data/"))

dir.create("Data", showWarnings = FALSE)
dir.create("Outputs", showWarnings = FALSE)
dir.create("Pipeline", showWarnings = FALSE)

Slov_raw_map <- read.table(paste0(realDataDir, "/newPat.map"))
Slov_raw_ped <- read.table(paste0(realDataDir, "/newPat.ped"))


#Fix the pedigree *********************************
Real_SNP_samples <- read.csv(paste0(realDataDir, "/SNP_samples_2022.csv"))
write.csv(Real_SNP_samples, "Data/SNP_samples_2022.csv", row.names = FALSE) #Just to make sure the file is in the right place and can be read in later
queen_ids <- Real_SNP_samples[Real_SNP_samples$biotype == "queen",]
queen_ids <- queen_ids$snp_id
dpc_ids <- Real_SNP_samples[Real_SNP_samples$biotype == "dpc",]
unknown_workers <- Real_SNP_samples[Real_SNP_samples$microlocation == "na",]
unknown_workers_id <- unknown_workers$snp_id

Real_data_pedigree <- read.csv(paste0(realDataDir, "/Real_Data_pedigree.csv"))
write.csv(Real_data_pedigree, "Data/Real_Data_pedigree.csv", row.names = FALSE) #Just to make sure the file is in the right place and can be read in later
Slov_raw_ped$V4 <- 0
# Match rows from pedigree to PED by ID
match_ids <- match(Slov_raw_ped$V2, Real_data_pedigree$ID)
# Fill sire (V3) where a match exists
Slov_raw_ped$V3[!is.na(match_ids)] <- Real_data_pedigree$FID[match_ids[!is.na(match_ids)]]
# Fill dam (V4) where a match exists
Slov_raw_ped$V4[!is.na(match_ids)] <- Real_data_pedigree$MID[match_ids[!is.na(match_ids)]]
#remove the unknown workers 
Slov_raw_ped <- Slov_raw_ped[!Slov_raw_ped$V2 %in% unknown_workers_id, ]

# Format the map file ********************************
Fix_map <- Slov_raw_map[,2]

# Function to extract the desired parts and create a data frame
extract_parts <- function(x) {
  parts <- unlist(strsplit(x, "[._]"))
  chromosome <- paste(parts[2], paste(parts[3], parts[4], sep="."), sep="_")
  position <- as.numeric(parts[5])
  ref_allele <- parts[6]
  data.frame(Chromosome = chromosome, Position = position, RefAllele = ref_allele, stringsAsFactors = FALSE)
}

# Organise the map (we don't have the Genetic distance colummn yet and will add that at the end)
Slov_map_refAll <- do.call(rbind, lapply(Fix_map, extract_parts))
Slov_map_refAll$markerID <- Fix_map
write.table(Slov_map_refAll, file = "Data/Slov_map_refAllele.map", quote = FALSE, col.names = TRUE, row.names = FALSE, sep = " ")

AB_to_12(ped_file = paste0(realDataDir, "/newPat.ped"), map_ref_file = "Data/Slov_map_refAllele.map", output_file_prefix = "Data/newPat_12")

Slov_map <- read.table("Data/newPat_12.map")
colnames(Slov_map) <- c("Chromosome", "markerID", "GeneticDistance", "Position")
Slov_ped <- read.table("Data/newPat_12.ped")


# Next we only want chromosomes beginning with NC (NW are those with unknown chromomsomes)
filter_chromosome_nc <- function(df) {
  # Filter the dataframe to keep only rows where the Chromosome column starts with "NC"
  filtered_df <- df[grep("^NC", df$Chromosome), ]
  return(filtered_df)
}

Slov_map_filtered <- filter_chromosome_nc(Slov_map)
# Change the chromosome number
nrow(Slov_map_filtered)


#Slov_ped_filtered <- filter_columns_nc(Slov_raw_ped)
#ncol(Slov_ped_filtered)
write.table(unique(Slov_map_filtered$markerID), "Data/Slov_map_filtered_markers.txt", row.names = FALSE, quote=F, col.names = FALSE)

system(paste0(pathToPlink, "/plink --file Data/newPat_12 --extract Data/Slov_map_filtered_markers.txt --recode --allow-extra-chr --out Data/Slov_fM"))


# ---  Map Chromosomes numerically ---
# PLINK writes Slov_fM.ped/.map with markers sorted by chromosome and position,
# which is NOT the order of Slov_map_filtered (input order, sorted by marker name as text).
# So rename the chromosomes in PLINK's own map, keeping its row order.
Slov_fM_plink_map <- read.table("Data/Slov_fM.map", stringsAsFactors = FALSE,
                                col.names = c("Chromosome", "markerID", "GeneticDistance", "Position"))

Slov_map_filtered_chrom <- Slov_fM_plink_map %>%
  dplyr::mutate(Chromosome = case_when(
    Chromosome == "NC_007070.3" ~ 1,
    Chromosome == "NC_007071.3" ~ 2,
    Chromosome == "NC_007072.3" ~ 3,
    Chromosome == "NC_007073.3" ~ 4,
    Chromosome == "NC_007074.3" ~ 5,
    Chromosome == "NC_007075.3" ~ 6,
    Chromosome == "NC_007076.3" ~ 7,
    Chromosome == "NC_007077.3" ~ 8,
    Chromosome == "NC_007078.3" ~ 9,
    Chromosome == "NC_007079.3" ~ 10,
    Chromosome == "NC_007080.3" ~ 11,
    Chromosome == "NC_007081.3" ~ 12,
    Chromosome == "NC_007082.3" ~ 13,
    Chromosome == "NC_007083.3" ~ 14,
    Chromosome == "NC_007084.3" ~ 15,
    Chromosome == "NC_007085.3" ~ 16,
    TRUE ~ 0
  ))


Slov_map_filtered_chrom <- Slov_map_filtered_chrom[, c("Chromosome", "markerID", "GeneticDistance", "Position")]

# Checks: every chromosome recognised, same marker order as PLINK's map,
# and the bp position in each marker name agrees with the Position column
stopifnot(all(Slov_map_filtered_chrom$Chromosome %in% 1:16))
stopifnot(identical(Slov_map_filtered_chrom$markerID, Slov_fM_plink_map$markerID))
stopifnot(all(Slov_map_filtered_chrom$Position == as.numeric(sub(".*_", "", Slov_map_filtered_chrom$markerID))))

# --- Save Final Map File --- (must be the same name as the ped file to work in PLINK)
write.table(Slov_map_filtered_chrom, file = "Data/Slov_fM.map", quote = FALSE, col.names = FALSE, row.names = FALSE, sep = " ")


#### ---- PLINK quality control ###################################################################################################
setwd("Data")

# Step 1: Quality control with PLINK
# Markers first, then samples: in a single PLINK call --mind is applied before --geno,
# so sample missingness would also count markers that --geno/--maf remove anyway.
system(paste0(pathToPlink, "/plink --file Slov_fM --make-bed --geno 0.1 --maf 0.01 --out Slov_fM_QC_markers"))
# Step 2: sample QC as in the lab's standard QC script: remove individuals with call rate < 0.90
# (F_MISS >= 0.10 in .imiss) or heterozygosity rate outside mean +- 6 SD (mean/SD over all samples).
# Heterozygosity rate = (non-missing - observed homozygous) / non-missing genotypes (from .het).
# The heterozygosity criterion removes DPC B0003549 (het rate 0.058 vs mean ~0.28; most of its
# heterozygous calls are lost: allele dropout or not a diploid sample), which passed --mind (9.9% missing).
system(paste0(pathToPlink, "/plink --bfile Slov_fM_QC_markers --missing --het --out Slov_fM_QC_markers"))
imiss <- read.table("Slov_fM_QC_markers.imiss", header = TRUE, stringsAsFactors = FALSE)
het <- read.table("Slov_fM_QC_markers.het", header = TRUE, stringsAsFactors = FALSE)
stopifnot(identical(imiss$IID, het$IID))
het$het_rate <- (het$N.NM. - het$O.HOM.) / het$N.NM.
het_mean <- mean(het$het_rate); het_sd <- sd(het$het_rate)
low_callrate <- imiss$F_MISS >= 0.10
out_het <- abs(het$het_rate - het_mean) > 6 * het_sd
ind_exclude <- imiss[low_callrate | out_het, c("FID", "IID")]
print(data.frame(ind_exclude, F_MISS = imiss$F_MISS[low_callrate | out_het], het_rate = het$het_rate[low_callrate | out_het],
                 reason = ifelse(low_callrate & out_het, "call rate + heterozygosity", ifelse(low_callrate, "call rate", "heterozygosity"))[low_callrate | out_het]))
write.table(ind_exclude, "IndividualsToExcludeMissHet.txt", quote = FALSE, row.names = FALSE, col.names = FALSE)

# Plot: call rate vs heterozygosity rate per individual, with the two thresholds
png("Slov_fM_QC_markers_imiss-vs-het.png", width = 1600, height = 1200, res = 200)
plot(1 - imiss$F_MISS, het$het_rate, pch = 16, cex = 0.8, col = ifelse(low_callrate | out_het, "#eb6834", "#52514e"),
     xlab = "Genotype call rate", ylab = "Heterozygosity rate", main = "Real data: sample QC (after marker QC)")
abline(v = 0.90, lty = 2); abline(h = het_mean + c(-6, 6) * het_sd, lty = 2)
text(1 - imiss$F_MISS[low_callrate | out_het], het$het_rate[low_callrate | out_het], imiss$IID[low_callrate | out_het], pos = 4, cex = 0.7)
dev.off()

system(paste0(pathToPlink, "/plink --bfile Slov_fM_QC_markers --remove IndividualsToExcludeMissHet.txt --make-bed --out Slov_fM_QC_allInd"))

system(paste0(pathToPlink, "/plink --bfile Slov_fM_QC_allInd --recode --out Slov_fM_QC_allInd"))
Slov_fm_QC_ped <- read.table("Slov_fM_QC_allInd.ped")
#Identify which queen was removed 
ped_id <- Slov_fm_QC_ped$V2
#which queen_id is not in ped_id?
removed_queen <- setdiff(queen_ids, ped_id)
#Which workers are the offspring of the removed queen? 
real_ped = read.csv(paste0(realDataDir, "/Real_Data_pedigree.csv"), header = TRUE, stringsAsFactors = FALSE)
workers_to_remove <- data.frame(Fam = "AMEL", ID = real_ped$ID[real_ped$MID %in% removed_queen])
write.table(workers_to_remove, "workers_to_remove.txt", quote = FALSE, row.names = FALSE, col.names = FALSE, sep=" ")
final_prefix <- if (is.na(mafFinal)) "Slov_fM_QC" else "Slov_fM_QC_allMAF"
system(paste0(pathToPlink, "/plink --bfile Slov_fM_QC_allInd --remove workers_to_remove.txt --recode --make-bed --out ", final_prefix))

if (!is.na(mafFinal)) {
  # MAF over all final samples (PLINK's default would use only "founders", i.e. samples without parents in the .fam)
  system(paste0(pathToPlink, "/plink --bfile Slov_fM_QC_allMAF --freq --nonfounders --out Slov_fM_QC_allMAF"))
  frq <- read.table("Slov_fM_QC_allMAF.frq", header = TRUE, stringsAsFactors = FALSE)
  keep_markers <- frq$SNP[frq$MAF > mafFinal]
  write.table(keep_markers, paste0("Markers_MAF_above_", mafFinal, ".txt"), quote = FALSE, row.names = FALSE, col.names = FALSE)
  system(paste0(pathToPlink, "/plink --bfile Slov_fM_QC_allMAF --extract Markers_MAF_above_", mafFinal, ".txt --recode --make-bed --out Slov_fM_QC"))
  n_final <- nrow(read.table("Slov_fM_QC.bim"))
  if (n_final != length(keep_markers)) stop("Slov_fM_QC has ", n_final, " markers, expected ", length(keep_markers))
  print(paste0("MAF > ", mafFinal, " (over ", max(frq$NCHROBS) / 2, " samples): kept ", n_final, " of ", nrow(frq), " markers"))
  print(table(read.table("Slov_fM_QC.bim")$V1))
}


save.image(file = paste0(workingDir, "/Real_data/Pipeline/1_RealData_prepared.Rdata"))
