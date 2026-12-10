#######################################################################################################################
#*****  3b: Imputation accuracy by K-fold masking cross-validation, real data (one pedigree per run)  *****
#######################################################################################################################
# Masks 1/K of the observed calls per fold, re-runs Beagle 4.0 exactly as in 3_RunBeagle_realData.R and scores the
# imputed genotypes against the hidden calls. See 3b_Imputation_CV_functions.R.
#
# NOTE: the pedigree files used in 3_RunBeagle_realData.R do not match the VCF sample IDs ("AMEL_<id>" in the
# VCF, "<id>" / "\"<id>\"" in the ped files), so Beagle phased the real data WITHOUT a pedigree. Here the
# pedigree is written with write_beagle_ped(), which uses the VCF IDs. Pedigree individuals that are not in
# the VCF are dropped and parents that are not in the VCF are set to 0.
#
# Inputs:
#   Data/Slov_fM_QC_ACformat_sorted_biallelic_noDupPos.vcf.gz   genotypes given to Beagle
#   matPed: Data/Real_Data_pedigree.csv  (ID, FID, MID)
#   recPed: Outputs/AlphaAssign/Alpha_pedigree_Real.txt
#   noPed:  no pedigree (baseline)
# Output:
#   Outputs/ImputationCV/3b_ImputationCV_<Ped>.RData      (cond, summ: summary tables)
#   Outputs/ImputationCV/3b_ImputationCV_<Ped>_cv.RData   (cond, cv: input / CV-imputed genotypes, folds)
#   Outputs/ImputationCV/logs/<Ped>/                    Beagle logs
#
# Usage: Rscript 3b_Imputation_CV_realData.R <workingDir> <softwareDir> <Ped: matPed|recPed|noPed>
#                                            [nFolds = 10] [seed = 2026] [nthreads = 1] [keepTmp = FALSE]
#######################################################################################################################
rm(list = ls())
suppressMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
workingDir  <- args[1]
softwareDir <- args[2]
Ped         <- match.arg(args[3], c("matPed", "recPed", "noPed"))
nFolds      <- if (length(args) >= 4) as.integer(args[4]) else 10L
seed        <- if (length(args) >= 5) as.integer(args[5]) else 2026L
nthreads    <- if (length(args) >= 6) as.integer(args[6]) else 1L
keepTmp     <- if (length(args) >= 7) as.logical(args[7]) else FALSE

setwd(paste0(workingDir, "/Real_data/"))
source(paste0(workingDir, "/Scripts/3_RunBeagle_functions.R"))
source(paste0(workingDir, "/Scripts/3b_Imputation_CV_functions.R"))

cvDir <- "Outputs/ImputationCV"
dir.create(cvDir, recursive = TRUE, showWarnings = FALSE)
cond <- data.frame(Dataset = "Real", Rep = NA_integer_, GE = "Real", Array = "Real", Pedigree = Ped)
print(cond)

input_vcf <- "Data/Slov_fM_QC_ACformat_sorted_biallelic_noDupPos.vcf.gz"

#---- Pedigree for Beagle ----
ped_file <- NULL
if (Ped != "noPed") {
  src <- if (Ped == "matPed") "Data/Real_Data_pedigree.csv" else "Outputs/AlphaAssign/Alpha_pedigree_Real.txt"
  ped_file <- file.path(cvDir, paste0("ped_", Ped, "_Beagle.txt"))
  write_beagle_ped(pedigree_file = src, vcf_file = input_vcf, out_file = ped_file, drop_missing = TRUE)
}

#---- Genetic map for Beagle (as in step 3: chromosome-wide honeybee rates) ----
map_file <- file.path(cvDir, "map_Real_Beagle.map")
write_beagle_map(input_vcf, map_file, rate_cM_per_Mb = honeybee_rates_cM_per_Mb)

#---- Cross-validation (same seed for all pedigrees -> identical masks) ----
# tmp folder suffix "_map": finished folds are reused on restart, so do not mix them with folds phased without a map
cv <- impute_cv(input_vcf = input_vcf, ped = ped_file, map = map_file, K = nFolds, seed = seed,
                tmpDir = file.path(cvDir, paste0("tmp_", Ped, "_map")), logDir = file.path(cvDir, "logs", Ped),
                beagleJar = file.path(softwareDir, "beagle.4.0.jar"), nthreads = nthreads, keepTmp = keepTmp)

#---- Roles from the maternal pedigree: individuals with a mother are workers ----
mp <- read.csv("Data/Real_Data_pedigree.csv", colClasses = "character")
roles <- setNames(ifelse(mp$MID != "0", "worker", "queen"), mp$ID)

#---- Summaries ----
summ <- summarise_cv(cv, roles = roles)
print(summ$per_fold, digits = 4)
print(summ$pooled, digits = 4)

save(cond, summ, file = file.path(cvDir, paste0("3b_ImputationCV_", Ped, ".RData")))
save(cond, cv, file = file.path(cvDir, paste0("3b_ImputationCV_", Ped, "_cv.RData")))   # per-cell matrices (large)
if (!keepTmp) unlink(file.path(cvDir, paste0("tmp_", Ped)), recursive = TRUE)
print("Done")
