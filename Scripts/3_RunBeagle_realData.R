#######################################################################################################################
#########   BEAGLE 4.0 Phasing          ########################################################
#######################################################################################################################

#Everything has been generated, pedigree files have been generated, quality control has been done. Now to phase!

#We will phase with and without pedigree information to see what difference this makes to phasing
#We are phasing by chromosome:ensures biological accuracy, improves computational efficiency, 
#                             and avoids confusing the phasing algorithm with unrelated recombination patterns across different chromosomes.

rm(list=ls())


args = commandArgs(trailingOnly=TRUE)
workingDir = args[1]
softwareDir = args[2]
pathToPlink <- softwareDir 
pathToBeagle <- softwareDir

source(paste0(workingDir, "/Scripts/3_RunBeagle_functions.R"))


setwd(paste0(workingDir, "/Real_data/"))
dir.create("Outputs/Beagle_phasing", showWarnings = FALSE)

#******** REAL DATA *********************************************************************************************


#Need to modify the ped files for BEAGLE (genotypes need to being the 0ACGT format not 0,1,2,9) 
print("Converting to AC format for Beagle")
realPed = read.table("Data/Slov_fM_QC.ped", header = F, stringsAsFactors = F)
realPed_AC <- convert_ped_genotypes(ped_data = realPed)

write.table(realPed_AC, file = paste0("Data/Slov_fM_QC_ACformat.ped"), quote = FALSE, sep = " ", row.names = FALSE, col.names = F)
system(paste0("cp Data/Slov_fM_QC.map Data/Slov_fM_QC_ACformat.map")) 

system(paste0(pathToPlink,"/plink --file Data/Slov_fM_QC_ACformat  --recode vcf --out Data/Slov_fM_QC_ACformat"))   #make a vcf of the QC for phasing
system("bcftools sort Data/Slov_fM_QC_ACformat.vcf -Oz -o Data/Slov_fM_QC_ACformat_sorted.vcf.gz")
system("tabix -p vcf Data/Slov_fM_QC_ACformat_sorted.vcf.gz")

# # Step 3.5: Check for duplicate positions
system("bcftools query -f '%CHROM\\t%POS\\n' Data/Slov_fM_QC_ACformat_sorted.vcf.gz | sort | uniq -d")

# # Step 3.6: Normalize and remove duplicate records
system("bcftools norm -m -any Data/Slov_fM_QC_ACformat_sorted.vcf.gz -Oz -o Data/Slov_fM_QC_ACformat_sorted_biallelic.vcf.gz")
system("tabix -p vcf Data/Slov_fM_QC_ACformat_sorted_biallelic.vcf.gz")
system("bcftools norm -d all Data/Slov_fM_QC_ACformat_sorted_biallelic.vcf.gz -Oz -o Data/Slov_fM_QC_ACformat_sorted_biallelic_noDupPos.vcf.gz")
system("tabix -p vcf Data/Slov_fM_QC_ACformat_sorted_biallelic_noDupPos.vcf.gz")



# Beagle pedigree files: IDs must match the VCF sample IDs (AMEL_<id>), otherwise Beagle silently ignores the pedigree.
# Pedigree individuals that are not in the VCF are dropped and parents not in the VCF are set to 0.
# (Before: unquoted/quoted IDs without the AMEL_ prefix, so the real data was phased without a pedigree;
#  the maternal file also skipped its first data row with NR>2.)
realVCF <- "Data/Slov_fM_QC_ACformat_sorted_biallelic_noDupPos.vcf.gz"
write_beagle_ped(pedigree_file = "Data/Real_Data_pedigree.csv",
                 vcf_file      = realVCF,
                 out_file      = "Data/Real_Data_pedigree_Beagle.txt",
                 drop_missing  = TRUE)
write_beagle_ped(pedigree_file = "Outputs/AlphaAssign/Alpha_pedigree_Real.txt",
                 vcf_file      = realVCF,
                 out_file      = "Outputs/AlphaAssign/Alpha_pedigree_Real_Beagle.txt",
                 drop_missing  = TRUE)

# Genetic map (map=): chromosome-wide honeybee rates (cM/Mb, honeybee_rates_cM_per_Mb in 3_RunBeagle_functions.R)
# applied to the Amel_4.5 positions of the VCF markers. Note: Beagle 4.0 r1399 reads map= but does not use it
# (MainHelper ignores the genetic map; map= is not in its help text or manual), so it does not change the phasing.
realMap <- "Data/Slov_GeneticMap_Beagle.map"
write_beagle_map(realVCF, realMap, rate_cM_per_Mb = honeybee_rates_cM_per_Mb)

# PHASING WITHOUT PEDIGREE (since 2026-12-10)
# The real data is phased (and imputed) without ped=. In the simulation, Beagle 4.0's pedigree mode lowered imputation
# accuracy in every scenario and, at a density like the real chip (2K), gave no better (maternal) or clearly worse
# (reconstructed pedigree) phasing; see Notes/2026-11-17_Imputation_Phasing_Accuracy.md, section 31.
# The pedigree is still used in step 5 to assign the haplotypes to the parents (Route 1: dam + reconstructed sire,
# Route 2: dam only); both routes now start from this one phasing.
# The Beagle ped files above are still written but no longer used here. The old pedigree phasings
# (Slov_PHASED_matPedigree_* / Slov_PHASED_recPedigree_*) are left in Outputs/Beagle_phasing and not read any more.
for (i in 1:16) {
  print(paste("Phasing without pedigree, chr", i))
  beagle_cmd <- paste0(
    "java -jar ", pathToBeagle, "/beagle.4.0.jar gt=", realVCF, " map=", realMap, " out=Outputs/Beagle_phasing/Slov_PHASED_noPedigree_chr",
    i, " phase-its=20 impute-its=20 burnin-its=20 chrom=", i
  )
  system(beagle_cmd)
}


# Use PLINK to convert phased VCFs to .map files (only the no-pedigree phasing)
setwd("Outputs/Beagle_phasing")
vcf_files <- list.files(pattern = "^Slov_PHASED_noPedigree_chr[0-9]+\\.vcf\\.gz$")
for (f in vcf_files) {
 base <- sub("\\.vcf\\.gz$", "", f)
 # Beagle and PLINK write <base>.log: keep Beagle's log before PLINK overwrites it
 log <- paste0(base, ".log")
 if (file.exists(log) && !grepl("PLINK", readLines(log, n = 1)))
   file.copy(log, paste0(base, ".beagle.log"), overwrite = TRUE)
 plink_cmd <- paste0(pathToPlink, "/plink --vcf ", f, " --recode --double-id --allow-extra-chr --out ", base)
 system(plink_cmd)
}##

#Compress and index all uncompressed VCFs
vcf_plain <- list.files(pattern = "\\.vcf$")
for (f in vcf_plain) {
 if (!file.exists(paste0(f, ".gz"))) {
   system(paste("bgzip", f))
 }
}
vcf_gz <- list.files(pattern = "\\.vcf\\.gz$")
for (f in vcf_gz) {
 if (!file.exists(paste0(f, ".tbi"))) {
   system(paste("tabix -p vcf", f))
 }
}


save.image(file = paste0(workingDir, "/Real_data/Pipeline/3_Beagle.Rdata"))