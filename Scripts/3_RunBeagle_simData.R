#######################################################################################################################
#########   BEAGLE 4.0 Phasing          ########################################################
#######################################################################################################################

#Everything has been generated, pedigree files have been generated, quality control has been done. Now to phase!

#We will phase with and without pedigree information to see what difference this makes to phasing
#We are phasing by chromosome:ensures biological accuracy, improves computational efficiency, 
#                             and avoids confusing the phasing algorithm with unrelated recombination patterns across different chromosomes.

rm(list=ls())

args = commandArgs(trailingOnly=TRUE)
Rep = args[1]
workingDir = args[2]
softwareDir = args[3]
# Optional 4th argument: FALSE = do not re-phase NoGE (keeps the existing NoGE Beagle output). Default TRUE.
runNoGE = if (length(args) >= 4) as.logical(args[4]) else TRUE
# Optional 5th argument: which pedigrees to phase with, comma-separated, any of matPed,recPed,noPed.
# Default: all three. Use "noPed" to add the no-pedigree runs without re-phasing matPed/recPed.
pedTypes = if (length(args) >= 5) strsplit(args[5], ",")[[1]] else c("matPed", "recPed", "noPed")
stopifnot(length(pedTypes) > 0, all(pedTypes %in% c("matPed", "recPed", "noPed")))
print(paste("Phasing with:", paste(pedTypes, collapse = ", ")))
pathToPlink <- softwareDir
pathToBeagle <- softwareDir

repDir = paste0(workingDir, "/SimRep", Rep, "/")

# Set working directory
setwd(repDir)


source(paste0(workingDir, "/Scripts/3_RunBeagle_functions.R"))

dir.create("Outputs/Beagle_phasing", showWarnings = FALSE)

nSNP_array <- rbind(c(3125, 5L), c(108, 4L), c(50, 3L), c(10, 2L), c(1,1L))

# First, convert the PED after QC to AC format
for (n in 1:nrow(nSNP_array)){
  #Need to modify the ped files for BEAGLE (genotypes need to being the 0ACGT format not 0,1,2,9) 
  print("Converting to AC format for Beagle")
  # NoGE
  ped_NoGE = read.table(paste0("Data/Sim_NoGE/SNP_", nSNP_array[n,2], "_NoGE_QC.ped"), header = F, stringsAsFactors = F)
  ped_NoGE_AC <- convert_ped_genotypes(ped_data = ped_NoGE)

  ped_WithGE = read.table(paste0("Data/Sim_WithGE/SNP_", nSNP_array[n,2], "_WithGE_QC.ped"), header = F, stringsAsFactors = F)
  ped_WithGE_AC <- convert_ped_genotypes(ped_data = ped_WithGE)

  write.table(ped_NoGE_AC, file = paste0("Data/Sim_NoGE/SNP_", nSNP_array[n,2], "_NoGE_QC_ACformat.ped"), quote = FALSE, sep = " ", row.names = FALSE, col.names = F)
  system(paste0("cp Data/Sim_NoGE/SNP_", nSNP_array[n,2], "_NoGE_QC.map Data/Sim_NoGE/SNP_", nSNP_array[n,2], "_NoGE_QC_ACformat.map")) 

  write.table(ped_WithGE_AC, file = paste0("Data/Sim_WithGE/SNP_", nSNP_array[n,2], "_WithGE_QC_ACformat.ped"), quote = FALSE, sep = " ", row.names = FALSE, col.names = F)
  system(paste0("cp Data/Sim_WithGE/SNP_", nSNP_array[n,2], "_WithGE_QC.map Data/Sim_WithGE/SNP_", nSNP_array[n,2], "_WithGE_QC_ACformat.map"))


  system(paste0(pathToPlink,"/plink --file Data/Sim_NoGE/SNP_", nSNP_array[n,2], "_NoGE_QC_ACformat  --recode vcf --out Data/Sim_NoGE/SNP_", nSNP_array[n,2], "_NoGE_QC_ACformat"))   #make a vcf of the QC for phasing
  system(paste0(pathToPlink,"/plink --file Data/Sim_WithGE/SNP_", nSNP_array[n,2], "_WithGE_QC_ACformat --recode vcf --out Data/Sim_WithGE/SNP_", nSNP_array[n,2], "_WithGE_QC_ACformat"))   #make a vcf of the QC for phasing
}


nSNP_array <- c(4,5)
setwd(repDir)

# Genetic map (map=): the sim .map files hold AlphaSimR's own genetic map (cM, column 3), but the VCF
# positions are site indices (1..3200), so without map= Beagle treated each chromosome as ~0.003 cM.
for (n in nSNP_array) {
  for (GE in c("NoGE", "WithGE")) {
    write_beagle_map(vcf_file  = paste0("Data/Sim_", GE, "/SNP_", n, "_", GE, "_QC_ACformat.vcf"),
                     out_file  = paste0("Data/Sim_", GE, "/SNP_", n, "_", GE, "_QC_ACformat_Beagle.map"),
                     plink_map = paste0("Data/Sim_", GE, "/SNP_", n, "_", GE, "_QC_ACformat.map"))
  }
}

#PHASING With maternal true PEDIGREE
if ("matPed" %in% pedTypes) for (n in nSNP_array){
  for (i in 1:16) {

    write_beagle_ped(pedigree_file = paste0("Data/SimData_Pedigree_Full_Maternal_NoGE_SNP", n, ".txt"),
                     vcf_file      = paste0("Data/Sim_NoGE/SNP_", n, "_NoGE_QC_ACformat.vcf"),
                     out_file      = paste0("Data/SimData_Pedigree_Full_Maternal_NoGE_SNP", n, "_Beagle.txt"))
    write_beagle_ped(pedigree_file = paste0("Data/SimData_Pedigree_Full_Maternal_WithGE_SNP", n, ".txt"),
                     vcf_file      = paste0("Data/Sim_WithGE/SNP_", n, "_WithGE_QC_ACformat.vcf"),
                     out_file      = paste0("Data/SimData_Pedigree_Full_Maternal_WithGE_SNP", n, "_Beagle.txt"))

    beagle_cmd_noGE <- paste0(
      "java -jar ", pathToBeagle, "/beagle.4.0.jar gt=Data/Sim_NoGE/SNP_", n, "_NoGE_QC_ACformat.vcf map=Data/Sim_NoGE/SNP_", n, "_NoGE_QC_ACformat_Beagle.map ped=Data/SimData_Pedigree_Full_Maternal_NoGE_SNP", n, "_Beagle.txt out=Outputs/Beagle_phasing/SNP_", n, "_NoGE_PHASED_matPedigree_chr", 
      i, " phase-its=20 impute-its=20 burnin-its=20 chrom=", i
    )
    #window=200 overlap=50 
    if (runNoGE) system(beagle_cmd_noGE)

    
    beagle_cmd_withGE <- paste0(
      "java -jar ", pathToBeagle, "/beagle.4.0.jar gt=Data/Sim_WithGE/SNP_", n, "_WithGE_QC_ACformat.vcf map=Data/Sim_WithGE/SNP_", n, "_WithGE_QC_ACformat_Beagle.map ped=Data/SimData_Pedigree_Full_Maternal_WithGE_SNP", n, "_Beagle.txt out=Outputs/Beagle_phasing/SNP_", n, "_WithGE_PHASED_matPedigree_chr", 
      i, " phase-its=20 impute-its=20 burnin-its=20 chrom=", i
    )
    #window=200 overlap=50 
    system(beagle_cmd_withGE)
  }
}


#PHASING WITH RECONSTRUCTED PEDIGREE
if ("recPed" %in% pedTypes) for (n in nSNP_array){
  for (i in 1:16) {
    snp_size = c("4" = "2k", "5" = "50k")

    write_beagle_ped(pedigree_file = paste0("Outputs/AlphaAssign/Alpha_pedigree_", snp_size[as.character(n)], "_NoGE.txt"),
                     vcf_file      = paste0("Data/Sim_NoGE/SNP_", n, "_NoGE_QC_ACformat.vcf"),
                     out_file      = paste0("Outputs/AlphaAssign/Alpha_pedigree_", snp_size[as.character(n)], "_NoGE_Beagle.txt"))


    beagle_cmd_noGE <- paste0(
      "java -jar ", pathToBeagle, "/beagle.4.0.jar gt=Data/Sim_NoGE/SNP_", n, "_NoGE_QC_ACformat.vcf map=Data/Sim_NoGE/SNP_", n, "_NoGE_QC_ACformat_Beagle.map ped=Outputs/AlphaAssign/Alpha_pedigree_", snp_size[as.character(n)], "_NoGE_Beagle.txt out=Outputs/Beagle_phasing/SNP_", n, "_NoGE_PHASED_recPedigree_chr", 
      i, " phase-its=20 impute-its=20 burnin-its=20 chrom=", i
    )
    if (runNoGE) system(beagle_cmd_noGE)



    write_beagle_ped(pedigree_file = paste0("Outputs/AlphaAssign/Alpha_pedigree_", snp_size[as.character(n)], "_WithGE.txt"),
                     vcf_file      = paste0("Data/Sim_WithGE/SNP_", n, "_WithGE_QC_ACformat.vcf"),
                     out_file      = paste0("Outputs/AlphaAssign/Alpha_pedigree_", snp_size[as.character(n)], "_WithGE_Beagle.txt"))

    beagle_cmd_withGE <- paste0(
      "java -jar ", pathToBeagle, "/beagle.4.0.jar gt=Data/Sim_WithGE/SNP_", n, "_WithGE_QC_ACformat.vcf map=Data/Sim_WithGE/SNP_", n, "_WithGE_QC_ACformat_Beagle.map ped=Outputs/AlphaAssign/Alpha_pedigree_", snp_size[as.character(n)], "_WithGE_Beagle.txt out=Outputs/Beagle_phasing/SNP_", n, "_WithGE_PHASED_recPedigree_chr", 
      i, " phase-its=20 impute-its=20 burnin-its=20 chrom=", i
    )
    system(beagle_cmd_withGE)
  }
}


#PHASING WITHOUT PEDIGREE (baseline): same settings, no ped=
if ("noPed" %in% pedTypes) for (n in nSNP_array){
  for (i in 1:16) {
    for (GE in c("NoGE", "WithGE")) {
      if (GE == "NoGE" && !runNoGE) next
      beagle_cmd <- paste0(
        "java -jar ", pathToBeagle, "/beagle.4.0.jar gt=Data/Sim_", GE, "/SNP_", n, "_", GE, "_QC_ACformat.vcf map=Data/Sim_", GE, "/SNP_", n, "_", GE, "_QC_ACformat_Beagle.map out=Outputs/Beagle_phasing/SNP_", n, "_", GE, "_PHASED_noPedigree_chr",
        i, " phase-its=20 impute-its=20 burnin-its=20 chrom=", i
      )
      system(beagle_cmd)
    }
  }
}



# Use PLINK to convert phased VCFs to .map files (only the pedigrees phased in this run)
setwd("Outputs/Beagle_phasing")
vcf_files <- list.files(pattern = "SNP_.*\\GE_PHASED_.*\\chr.*\\.vcf\\.gz$")
vcf_files <- vcf_files[grepl(paste0("_PHASED_(", paste(sub("Ped$", "Pedigree", pedTypes), collapse = "|"), ")_chr"), vcf_files)]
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


save.image(file = paste0(repDir, "/Pipeline/3_Beagle.Rdata"))
  