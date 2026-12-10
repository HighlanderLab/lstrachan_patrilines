#######################################################################################################################
#*****  5b: Imputation and phasing accuracy for simulated data (no re-phasing needed)  *****
#######################################################################################################################
# The "phased" stage is scored from the raw Beagle output (*_AllChrs, IDs as Beagle wrote them).
# The "flipped" stage is scored from the step-5 objects exactly as the pipeline produced them.
# Inputs (all already produced by steps 1, 4 and 5):
#   Data/SP_object.Rdata, Data/Pop_withFathers.Rdata         -> true haplotypes
#   Data/worker_pedigree.csv                                 -> roles (worker / queen / dpq)
#   Data/Sim_<GE>/SNP_<n>_<GE>_QC.ped/.map                   -> genotypes given to Beagle
#   Pipeline/4_Converting_PhasedVCF.Rdata                     -> phased haplotypes (before flipping);
#                                                                must include *_noPedigree_AllChrs (step 3 with noPed)
#   Pipeline/5_Haplotype_ParentAssignments_Route1/2.RData     -> flipped haplotypes (required; written by step 5)
#   Pipeline/5_Haplotype_ParentAssignments_noPed.RData        -> noPed per-ID haplotypes + noPed flipped haplotypes, Route 1 and 2
#                                                                (required; written by 5_Haplotype_ParentAssignments_noPed_simData.R)
#   Pipeline/5_Haplotype_ParentAssignments_matPed_Route1.RData -> matPed per-ID haplotypes incl. DPCs + matPed Route-1 flipped
#                                                                haplotypes (required; written by
#                                                                5_Haplotype_ParentAssignments_matPed_Route1_simData.R)
# Output:
#   Pipeline/5b_Phasing_Accuracy.RData with
#     phase_acc   one row per condition x stage x route x individual x chromosome
#                 (Route: NA before flipping; after flipping Route1 = assigned with the reconstructed pedigree,
#                 Route2 = with the maternal pedigree. recPed phasing -> Route1, matPed and noPed -> both)
#     imput_acc   one row per condition x individual
#     imput_pairs imputed vs true genotype at every input-missing site
#     label_check per condition: did Beagle see the pedigree (ped_ids_in_vcf; NA for noPed), and how many individuals
#                 the *_PhasedHaplotypes_* objects used by step 5 attach to the wrong haplotypes (recPed: step 4;
#                 matPed: the rebuilt objects of the matPed Route-1 step 5, a superset of step 4's with identical
#                 shared rows; noPed: noPed step 5)
#     controls    sanity checks (should be SER = 0 and parent-of-origin = 1)
#
# Usage: Rscript 5b_Phasing_Accuracy_simData.R <Rep> <workingDir>
#######################################################################################################################
rm(list = ls())
suppressMessages({
  library(AlphaSimR)
  library(SIMplyBee)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
Rep <- args[1]
workingDir <- args[2]
repDir <- paste0(workingDir, "/SimRep", Rep, "/")
setwd(repDir)
source(paste0(workingDir, "/Scripts/5b_Phasing_Accuracy_functions.R"))

#---- Truth ----
print("Reading the truth")
load("Data/SP_object.Rdata")
load("Data/Pop_withFathers.Rdata")
true_haplotypes <- pullSnpHaplo(PopMerged)
storage.mode(true_haplotypes) <- "integer"

ped <- read.csv("Data/worker_pedigree.csv")
roles <- c(setNames(rep("dpq", length(unique(ped$dpc))), unique(ped$dpc)),
           setNames(rep("queen", length(unique(ped$mother))), unique(ped$mother)),
           setNames(rep("worker", nrow(ped)), ped$id))

#---- Phased (step 4) and flipped (step 5) haplotypes ----
ph <- new.env()
load("Pipeline/4_Converting_PhasedVCF.Rdata", envir = ph)
r1_file <- "Pipeline/5_Haplotype_ParentAssignments_Route1.RData"
r2_file <- "Pipeline/5_Haplotype_ParentAssignments_Route2.RData"
r1 <- new.env(); r2 <- new.env()
# Both files are written by step 5 for every replicate. Stop rather than silently
# scoring only the "phased" stage when they are missing (older step-5 runs did not write them).
for (f in c(r1_file, r2_file)) {
  if (!file.exists(f)) stop("Missing ", f, " in ", repDir, " - rerun step 5 for this replicate first")
}
load(r1_file, envir = r1)
load(r2_file, envir = r2)
r0_file <- "Pipeline/5_Haplotype_ParentAssignments_noPed.RData"
if (!file.exists(r0_file)) {
  stop("Missing ", r0_file, " in ", repDir,
       " - run 5_Haplotype_ParentAssignments_noPed_simData.R (step 5 on the noPed phasing) for this replicate first")
}
r0 <- new.env()
load(r0_file, envir = r0)
rm1_file <- "Pipeline/5_Haplotype_ParentAssignments_matPed_Route1.RData"
if (!file.exists(rm1_file)) {
  stop("Missing ", rm1_file, " in ", repDir,
       " - run 5_Haplotype_ParentAssignments_matPed_Route1_simData.R (Route 1 on the matPed phasing) for this replicate first")
}
rm1 <- new.env()
load(rm1_file, envir = rm1)

arrays <- c("2k" = 4, "50k" = 5)
phase_acc <- list()
imput_acc <- list()
imput_pairs <- list()
label_check <- list()

for (GE in c("NoGE", "WithGE")) {
  for (arr in names(arrays)) {
    n <- arrays[[arr]]
    map <- read.table(paste0("Data/Sim_", GE, "/SNP_", n, "_", GE, "_QC.map"))
    input <- read_ped_genotypes(paste0("Data/Sim_", GE, "/SNP_", n, "_", GE, "_QC.ped"), map)

    for (pedType in c("recPed", "matPed", "noPed")) {
      cond <- data.frame(Rep = Rep, GE = GE, Array = arr, Pedigree = pedType)
      print(paste(GE, arr, pedType))

      # Did Beagle actually see the pedigree? (ped= IDs must match the VCF sample IDs; nothing to check for noPed)
      if (pedType == "noPed") {
        ped_ids_in_vcf <- NA_real_
      } else {
        ped_file <- if (pedType == "recPed") {
          paste0("Outputs/AlphaAssign/Alpha_pedigree_", arr, "_", GE, "_Beagle.txt")
        } else {
          paste0("Data/SimData_Pedigree_Full_Maternal_", GE, "_SNP", n, "_Beagle.txt")
        }
        vcf_ids <- vcf_sample_ids(paste0("Data/Sim_", GE, "/SNP_", n, "_", GE, "_QC_ACformat.vcf"))
        if (file.exists(ped_file)) {
          beagle_ped <- read.table(ped_file, colClasses = "character")
        } else {
          # Rebuild it the way 3_RunBeagle_simData.R does: awk '{print "1_"$1,"1_"$1,"1_"$2,"1_"$3}' + s/1_0/0/
          src <- read.table(sub("_Beagle\\.txt$", ".txt", ped_file), colClasses = "character")
          beagle_ped <- data.frame(src[, 1], src[, 1], src[, 2], src[, 3])
          beagle_ped[] <- lapply(beagle_ped, function(x) ifelse(x == "0", "0", paste0("1_", x)))
        }
        ped_ids_in_vcf <- mean(setdiff(unlist(beagle_ped[, 2:4]), "0") %in% vcf_ids)
      }

      # Before flipping: Beagle's haplotypes, labelled with the IDs Beagle wrote (raw *_AllChrs object).
      # The per-ID *_PhasedHaplotypes_* objects that step 5 uses (recPed: step 4; matPed: rebuilt incl. DPCs by the
      # matPed Route-1 step 5; noPed: built by the noPed step 5) are NOT used here: Haplotype_using_pedigree() can
      # attach haplotypes to the wrong IDs. label_check records how many individuals are affected.
      raw <- get(paste0(GE, "_SNP", n, "_", sub("Ped$", "Pedigree", pedType), "_AllChrs"), envir = ph)
      phased <- raw_to_haplotypes(raw)
      pipeline_env <- switch(pedType, recPed = ph, matPed = rm1, noPed = r0)
      pipeline <- get(paste0(GE, "_SNP", arr, "_PhasedHaplotypes_", pedType), envir = pipeline_env)
      label_check[[length(label_check) + 1]] <- cbind(cond, ped_ids_in_vcf = ped_ids_in_vcf,
                                                      compare_labels(pipeline, phased))

      s <- score_phasing(phased, true_haplotypes, map, suffix = c("_1", "_2"), roles = roles)
      phase_acc[[length(phase_acc) + 1]] <- cbind(cond, Stage = "phased", Route = NA_character_, s)

      im <- score_imputation(input, phased, true_haplotypes, roles = roles)
      imput_acc[[length(imput_acc) + 1]] <- cbind(cond, im)
      ip <- imputed_pairs(input, phased, true_haplotypes)
      if (!is.null(ip)) imput_pairs[[length(imput_pairs) + 1]] <- cbind(cond, ip)

      # After flipping: Route1 assigned parent of origin with the reconstructed pedigree (dam + sire), Route2 with
      # the maternal pedigree (dam only). recPed phasing went through Route1, matPed and noPed through both.
      routes <- switch(pedType, recPed = "Route1", matPed = c("Route1", "Route2"), noPed = c("Route1", "Route2"))
      for (route in routes) {
        # Where each phasing x route result lives: main step 5 = recPed Route1 (r1) and matPed Route2 (r2);
        # matPed Route1 = matPed Route-1 step 5 (rm1); noPed both routes = noPed step 5 (r0)
        if (pedType == "noPed") {
          env <- r0; obj <- paste0(route, "_", GE, "_SNP", arr, "_noPed")
        } else if (pedType == "matPed" && route == "Route1") {
          env <- rm1; obj <- paste0("Route1_", GE, "_SNP", arr, "_matPed")
        } else {
          env <- if (route == "Route1") r1 else r2; obj <- paste0(route, "_", GE, "_SNP", arr)
        }
        slot <- if (route == "Route1") "results_flipped" else "phased_results_flipped"
        if (!exists(obj, envir = env, inherits = FALSE)) stop("No flipped haplotypes for ", obj, " in ", repDir)
        flipped <- as.matrix(get(obj, envir = env)[[slot]])
        s <- score_phasing(flipped, true_haplotypes, map, suffix = c("_maternal", "_paternal"), roles = roles)
        phase_acc[[length(phase_acc) + 1]] <- cbind(cond, Stage = "flipped", Route = route, s)
      }
    }
  }
}

phase_acc <- do.call(rbind, phase_acc)
imput_acc <- do.call(rbind, imput_acc)
imput_pairs <- if (length(imput_pairs)) do.call(rbind, imput_pairs) else NULL
label_check <- do.call(rbind, label_check)
print(label_check)

#---- Controls ----
print("Controls")
gm <- getGenMap(SP)
true_map <- data.frame(V1 = as.integer(gm$chr), V2 = gm$id, V3 = gm$pos, V4 = seq_len(nrow(gm)))
workers <- intersect(ped$id, sub("_[12]$", "", rownames(true_haplotypes)))
sel <- as.vector(rbind(paste0(workers, "_1"), paste0(workers, "_2")))
ctrl_truth <- true_haplotypes[sel, ]

# 1) truth against itself: SER 0, orientation 1
c1 <- score_phasing(ctrl_truth, true_haplotypes, true_map, roles = roles)
# 2) one switch inserted in the middle of chromosome 1: exactly 1 switch on chr1
c2_in <- ctrl_truth
chr1 <- gm$id[gm$chr == "1"]; half <- chr1[(length(chr1) %/% 2):length(chr1)]
odd <- seq(1, nrow(c2_in), 2)
tmp <- c2_in[odd, half]; c2_in[odd, half] <- c2_in[odd + 1, half]; c2_in[odd + 1, half] <- tmp
c2 <- score_phasing(c2_in, true_haplotypes, true_map, roles = roles)
controls <- data.frame(
  check = c("truth vs truth: max SER", "truth vs truth: min orientation",
            "one inserted switch: switches on chr1 (all workers)", "one inserted switch: switches elsewhere"),
  value = c(max(c1$ser, na.rm = TRUE), min(c1$orient_h1, na.rm = TRUE),
            paste(range(c2$n_switch[c2$chr == 1]), collapse = "-"), sum(c2$n_switch[c2$chr != 1])))
# 3) Route1 run on the true haplotypes: flipping should be perfect
if (exists("Route1_SimTrue", envir = r1, inherits = FALSE)) {
  c3_in <- as.matrix(r1$Route1_SimTrue$real_results_flipped)
  colnames(c3_in) <- sub("^[0-9]+\\.", "", colnames(c3_in))   # cbind of per-chr data frames prefixed "1.1_1"
  c3 <- score_phasing(c3_in, true_haplotypes, true_map,
                      suffix = c("_maternal", "_paternal"), roles = roles)
  controls <- rbind(controls, data.frame(check = "Route1_SimTrue: min orientation (should be 1)",
                                         value = min(c3$orient_h1, na.rm = TRUE)))
}
print(controls)

save(phase_acc, imput_acc, imput_pairs, label_check, controls, file = paste0(repDir, "/Pipeline/5b_Phasing_Accuracy.RData"))
print("Done")
