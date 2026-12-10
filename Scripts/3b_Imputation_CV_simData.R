#######################################################################################################################
#*****  3b: Imputation accuracy by K-fold masking cross-validation, simulated data (one condition per run)  *****
#######################################################################################################################
# Masks 1/K of the observed calls per fold, re-runs Beagle 4.0 exactly as in 3_RunBeagle_simData.R and scores the
# imputed genotypes against the hidden calls and against the simulated truth. See 3b_Imputation_CV_functions.R.
#
# One run = one replicate x GE x array x pedigree (each needs K x 16 Beagle runs), so the conditions run as
# separate jobs (sbatch/3b_Imputation_CV_simData_sbatch_loop.sh). The masks depend only on Rep, GE, Array and the
# seed, so the pedigrees of one GE x array are scored on identical masked cells.
#
# Inputs (from steps 1-3):
#   Data/Sim_<GE>/SNP_<n>_<GE>_QC_ACformat.vcf                    genotypes given to Beagle
#   matPed: Data/SimData_Pedigree_Full_Maternal_<GE>_SNP<n>.txt
#   recPed: Outputs/AlphaAssign/Alpha_pedigree_<Array>_<GE>.txt
#   noPed:  no pedigree (baseline)
#   Data/SP_object.Rdata, Data/Pop_withFathers.Rdata, Data/worker_pedigree.csv   truth and roles
# Output:
#   Outputs/ImputationCV/3b_ImputationCV_<GE>_<Array>_<Ped>.RData      (cond, summ: summary tables)
#   Outputs/ImputationCV/3b_ImputationCV_<GE>_<Array>_<Ped>_cv.RData   (cond, cv: input / CV-imputed genotypes, folds)
#   Outputs/ImputationCV/logs/<GE>_<Array>_<Ped>/                    Beagle logs (check the pedigree was read)
#
# Usage: Rscript 3b_Imputation_CV_simData.R <Rep> <workingDir> <softwareDir> <GE: NoGE|WithGE> <Array: 2k|50k>
#                                           <Ped: matPed|recPed|noPed> [nFolds = 10] [seed = 2026] [nthreads = 1]
#                                           [keepTmp = FALSE]
#######################################################################################################################
rm(list = ls())
suppressMessages({
  library(AlphaSimR)
  library(SIMplyBee)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
Rep         <- as.integer(args[1])
workingDir  <- args[2]
softwareDir <- args[3]
GE          <- match.arg(args[4], c("NoGE", "WithGE"))
Array       <- match.arg(args[5], c("2k", "50k"))
Ped         <- match.arg(args[6], c("matPed", "recPed", "noPed"))
nFolds      <- if (length(args) >= 7) as.integer(args[7]) else 10L
seed        <- if (length(args) >= 8) as.integer(args[8]) else 2026L
nthreads    <- if (length(args) >= 9) as.integer(args[9]) else 1L
keepTmp     <- if (length(args) >= 10) as.logical(args[10]) else FALSE

repDir <- paste0(workingDir, "/SimRep", Rep, "/")
setwd(repDir)
source(paste0(workingDir, "/Scripts/3_RunBeagle_functions.R"))
source(paste0(workingDir, "/Scripts/3b_Imputation_CV_functions.R"))

n <- c("2k" = 4L, "50k" = 5L)[[Array]]
tag <- paste(GE, Array, Ped, sep = "_")
cvDir <- "Outputs/ImputationCV"
dir.create(cvDir, recursive = TRUE, showWarnings = FALSE)
cond <- data.frame(Dataset = "Simulated", Rep = Rep, GE = GE, Array = Array, Pedigree = Ped)
print(cond)

input_vcf <- paste0("Data/Sim_", GE, "/SNP_", n, "_", GE, "_QC_ACformat.vcf")

#---- Pedigree for Beagle (IDs matched to the VCF, as in step 3) ----
ped_file <- NULL
if (Ped != "noPed") {
  src <- if (Ped == "matPed") {
    paste0("Data/SimData_Pedigree_Full_Maternal_", GE, "_SNP", n, ".txt")
  } else {
    paste0("Outputs/AlphaAssign/Alpha_pedigree_", Array, "_", GE, ".txt")
  }
  ped_file <- file.path(cvDir, paste0("ped_", tag, "_Beagle.txt"))
  write_beagle_ped(pedigree_file = src, vcf_file = input_vcf, out_file = ped_file)
}

#---- Genetic map for Beagle (as in step 3: AlphaSimR's own map from the .map file) ----
map_file <- file.path(cvDir, paste0("map_", GE, "_", Array, "_Beagle.map"))
write_beagle_map(vcf_file = input_vcf, out_file = map_file,
                 plink_map = paste0("Data/Sim_", GE, "/SNP_", n, "_", GE, "_QC_ACformat.map"))

#---- Cross-validation ----
# Same seed for all pedigrees of one Rep x GE x Array -> identical masks
mask_seed <- seed + 1000L * Rep + 10L * match(GE, c("NoGE", "WithGE")) + match(Array, c("2k", "50k"))
# tmp folder suffix "_map": finished folds are reused on restart, so do not mix them with folds phased without a map
cv <- impute_cv(input_vcf = input_vcf, ped = ped_file, map = map_file, K = nFolds, seed = mask_seed,
                tmpDir = file.path(cvDir, paste0("tmp_", tag, "_map")), logDir = file.path(cvDir, "logs", tag),
                beagleJar = file.path(softwareDir, "beagle.4.0.jar"), nthreads = nthreads, keepTmp = keepTmp)

#---- Truth and roles ----
load("Data/SP_object.Rdata")
load("Data/Pop_withFathers.Rdata")
true_haplotypes <- pullSnpHaplo(PopMerged)
storage.mode(true_haplotypes) <- "integer"
truth <- truth_alt_dosage(true_haplotypes, cv)
# Sanity check: in NoGE every observed call must equal the truth
if (GE == "NoGE") {
  mm <- mean(cv$obs != truth, na.rm = TRUE)
  if (mm > 0) warning("NoGE input differs from the truth in ", signif(100 * mm, 3), "% of calls: check the allele coding")
}

wp <- read.csv("Data/worker_pedigree.csv")
roles <- c(setNames(rep("dpq", length(unique(wp$dpc))), unique(wp$dpc)),
           setNames(rep("queen", length(unique(wp$mother))), unique(wp$mother)),
           setNames(rep("worker", nrow(wp)), wp$id))

#---- Summaries ----
summ <- summarise_cv(cv, roles = roles, truth = truth)
print(summ$per_fold, digits = 4)
print(summ$pooled, digits = 4)

save(cond, summ, file = file.path(cvDir, paste0("3b_ImputationCV_", tag, ".RData")))
save(cond, cv, file = file.path(cvDir, paste0("3b_ImputationCV_", tag, "_cv.RData")))   # per-cell matrices (large)
if (!keepTmp) unlink(file.path(cvDir, paste0("tmp_", tag)), recursive = TRUE)
print("Done")
