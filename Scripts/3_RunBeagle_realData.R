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

# Genetic map (map=): without it Beagle assumes 1 cM/Mb. Chromosome-wide honeybee rates (cM/Mb,
# honeybee_rates_cM_per_Mb in 3_RunBeagle_functions.R) applied to the Amel_4.5 positions of the VCF markers.
realMap <- "Data/Slov_GeneticMap_Beagle.map"
write_beagle_map(realVCF, realMap, rate_cM_per_Mb = honeybee_rates_cM_per_Mb)

#PHASING With Mat PEDIGREE
for (i in 1:16) {
  print(paste("Phasing with maternal pedigree, chr", i))

  beagle_cmd <- paste0(
    "java -jar ", pathToBeagle, "/beagle.4.0.jar gt=", realVCF, " map=", realMap, " ped=Data/Real_Data_pedigree_Beagle.txt out=Outputs/Beagle_phasing/Slov_PHASED_matPedigree_chr",
    i, " phase-its=20 impute-its=20 burnin-its=20 chrom=", i
  )
  #window=200 overlap=50
  system(beagle_cmd)
}

#PHASING WITH full reconstructed PEDIGREE
for (i in 1:16) {
  print(paste("Phasing with reconstructed pedigree, chr", i))
  beagle_cmd <- paste0(
    "java -jar ", pathToBeagle, "/beagle.4.0.jar gt=", realVCF, " map=", realMap, " ped=Outputs/AlphaAssign/Alpha_pedigree_Real_Beagle.txt out=Outputs/Beagle_phasing/Slov_PHASED_recPedigree_chr",
    i, " phase-its=20 impute-its=20 burnin-its=20 chrom=", i
  )
  #window=200 overlap=50 
  system(beagle_cmd)
}


# Use PLINK to convert phased VCFs to .map files
setwd("Outputs/Beagle_phasing")
vcf_files <- list.files(pattern = "Slov_PHASED.*\\.vcf\\.gz$")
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