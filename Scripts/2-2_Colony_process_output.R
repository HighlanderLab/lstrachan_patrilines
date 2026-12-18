#######################################################################################################################
# Colony: summarise the sire assignments of the FULL-LIKELIHOOD method
#######################################################################################################################
# Since 2026-12-11 (user decision) the reported Colony result is the full-likelihood (FL) best configuration,
# <prefix>.Paternity (OffspringID, InferredDad1, ProbDad1), in which Colony reconstructs the sibships jointly and
# can give a family an unsampled father. A worker counts as assigned when her inferred father is a sampled candidate
# (a DPQ / DPC); fathers named *n or #n are unsampled males inferred by Colony. No probability threshold is applied;
# counts with ProbDad1 >= 0.95 are written alongside.
# Only FL runs are used: the analysis method is read from the Colony input (.dat) in the same folder, and runs with
# another method are skipped (SNP5 in Data/Colony is a pairwise-likelihood run: its FL runs did not finish).
# Before 2026-12-11 this script summarised <prefix>.PairwisePaternity (Colony's pairwise parentage analysis); it is
# still counted, in the *_pairwise columns, to show it next to the FL result (step 9). For SNP5 only the pairwise
# columns are filled (from the PLS run: the pairwise step is identical in PLS and FL runs).
#
# Usage: Rscript 2-2_Colony_process_output.R <Rep> <workingDir> <softwareDir>
#   Simulated part for <workingDir>/SimRep<Rep> (skipped if it does not exist, e.g. workingDir = RealMAF03), then
#   the real data in <workingDir>/Real_data (Data/Colony).
# Output: SimRep<Rep>/Outputs/Colony/Colony_summary.csv, Real_data/Outputs/Colony/Colony_summary.csv

library(dplyr)
args = commandArgs(trailingOnly=TRUE)
Rep = args[1]
workingDir = args[2]
softwareDir = args[3]

repDir = paste0(workingDir, "/SimRep", Rep, "/")

# Analysis method of a Colony run, from its input file: 0 = pairwise likelihood, 1 = full likelihood, 2 = FL + PLS
colony_method <- function(dat) {
  l <- grep("Analysis method", readLines(dat, n = 60), value = TRUE)[1]
  if (is.na(l)) NA_integer_ else as.integer(sub("^\\s*([0-9]+).*", "\\1", l))
}

# FL paternity of one Colony run, or NULL (with a message) if missing or not a full-likelihood run.
# Returns the assignments (OffspringID, Sire, ProbDad) and the IDs of all offspring in the best configuration.
read_fl_paternity <- function(prefix, dat) {
  files <- c(paste0(prefix, ".Paternity"), paste0(prefix, ".BestConfig"), dat)
  if (!all(file.exists(files))) {
    message(prefix, ": skipped, missing ", paste(files[!file.exists(files)], collapse = ", "))
    return(NULL)
  }
  m <- colony_method(dat)
  if (is.na(m) || m != 1) {
    message(prefix, ": skipped, not a full-likelihood run (analysis method ", m, " in ", dat, ")")
    return(NULL)
  }
  pat <- read.csv(files[1], colClasses = "character")
  cfg <- read.table(files[2], header = TRUE, colClasses = "character")
  list(pat = data.frame(OffspringID = pat$OffspringID, Sire = pat$InferredDad1, ProbDad = as.numeric(pat$ProbDad1)),
       offspring = cfg[[1]])
}

# Pairwise paternity (Colony's pairwise parentage step, written by every run and identical for FL and PLS runs:
# checked on all 80 sim data sets with both), or NULL if missing. Returns the assignments and the number of
# offspring (rows of .PairwiseMaternity: every worker has a known mother).
read_pairwise_paternity <- function(prefix) {
  f <- paste0(prefix, ".PairwisePaternity")
  if (!file.exists(f)) return(NULL)
  x <- read.csv(f, colClasses = "character", check.names = FALSE)
  m <- paste0(prefix, ".PairwiseMaternity")
  list(pat = data.frame(OffspringID = x$OffspringID, Sire = x$CandidateID),
       n_offspring = if (file.exists(m)) nrow(read.csv(m, colClasses = "character", check.names = FALSE)) else NA)
}

#---- Simulated replicate ----
if (dir.exists(repDir)) {
  setwd(repDir)
  colony_summary <- data.frame()
  for (n in 1:5) {
    for (method in c("NoGE", "WithGE")) {
      prefix <- paste0("Data/Colony/", method, "_SNP", n)
      fl <- read_fl_paternity(prefix, paste0("Data/Colony/colony2_SNP", n, "_", method, ".dat"))
      pw <- read_pairwise_paternity(prefix)
      if (is.null(fl) && is.null(pw)) next
      known <- read.csv(paste0("Data/Sequoia/Known_Dpc_simulated_", method, "_SNP", n, ".csv"), colClasses = "character")
      colnames(known) <- c("OffspringID", "Mother", "TrueSire")
      is_correct <- function(a) a$Sire == known$TrueSire[match(a$OffspringID, known$OffspringID)]
      row <- data.frame(Rep = Rep, Method = method, SNP = n,
                        nOffspring = if (!is.null(fl)) length(fl$offspring) else pw$n_offspring,
                        nAssigned_Sires = NA, nCorrect_Sires = NA, nAssigned_Sires_p95 = NA, nCorrect_Sires_p95 = NA,
                        nAssigned_Sires_pairwise = NA, nCorrect_Sires_pairwise = NA)
      if (!is.null(fl)) {   # FL final: assigned to a sampled candidate
        a <- fl$pat[!grepl("^[*#]", fl$pat$Sire), ]
        a$correct <- is_correct(a)
        row$nAssigned_Sires <- nrow(a)
        row$nCorrect_Sires <- sum(a$correct, na.rm = TRUE)
        row$nAssigned_Sires_p95 <- sum(a$ProbDad >= 0.95)
        row$nCorrect_Sires_p95 <- sum(a$correct & a$ProbDad >= 0.95, na.rm = TRUE)
      }
      if (!is.null(pw)) {   # pairwise paternity
        row$nAssigned_Sires_pairwise <- nrow(pw$pat)
        row$nCorrect_Sires_pairwise <- sum(is_correct(pw$pat), na.rm = TRUE)
      }
      colony_summary <- rbind(colony_summary, row)
    }
  }
  print(colony_summary)
  dir.create("Outputs/Colony", showWarnings = FALSE)
  write.csv(colony_summary, file = paste0(repDir, "/Outputs/Colony/Colony_summary.csv"), quote=FALSE, row.names = FALSE)
} else {
  message("No ", repDir, ": simulated part skipped")
}

#---- Real data ----
realDir <- paste0(workingDir, "/Real_data/")
if (dir.exists(realDir)) {
  setwd(realDir)
  samples <- read.csv("Data/SNP_samples_2022.csv")  # written by real step 1 (same content as the top-level copy)
  workers <- samples$snp_id[samples$biotype == "worker"]
  # The old Data/Colony_inbreeding variant (2-2_Colony_realData_inbreeding.R) is redundant since the settings were
  # unified on 2026-11-23 and is not processed (its FL results there date from July, older than its input).
  runs <- list(c(prefix = "Data/Colony/Real_data", dat = "Data/Colony/colony2.dat", out = "Outputs/Colony"))
  for (run in runs) {
    fl <- read_fl_paternity(run[["prefix"]], run[["dat"]])
    if (is.null(fl)) next
    a <- fl$pat[!grepl("^[*#]", fl$pat$Sire) & fl$pat$OffspringID %in% workers, ]
    pw <- read_pairwise_paternity(run[["prefix"]])
    colony_summary_real <- data.frame(Rep = "Real_data",
      Method = "Real_data",
      SNP = "Real",
      nOffspring = sum(fl$offspring %in% workers),
      nAssigned_Sires = nrow(a),
      nAssigned_Sires_p95 = sum(a$ProbDad >= 0.95),
      nAssigned_Sires_pairwise = if (is.null(pw)) NA else sum(pw$pat$OffspringID %in% workers))
    print(colony_summary_real)
    dir.create(run[["out"]], showWarnings = FALSE, recursive = TRUE)
    write.csv(colony_summary_real, file = file.path(run[["out"]], "Colony_summary.csv"), quote=FALSE, row.names = FALSE)
  }
}
