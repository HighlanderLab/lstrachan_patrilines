#######################################################################################################################
#*****  0a: Relatedness of the real and the simulated bees  *****
#######################################################################################################################
# Part 1 - real vs simulated, like for like: VanRaden genomic relationships (AGHmatrix::Gmatrix with the call used
#   for the real data in the step-0 working copy: missingValue -9, ploidy 2, default maf 0), computed the same way for
#     real: Real_data/Data/Slov_fM_QC.raw (after QC: 8 queens, 4 DPCs, 241 workers, 1,658 SNPs)
#     sim:  SimRep<r>/Data/Sim_<GE>/SNP_<array>_<GE>_QC.ped (8 queens, 4 DPQs, 240 workers; default the 2K array
#           after QC, ~1,240 SNPs, with genotyping errors as in the real data)
#   In both, allele frequencies come from all genotyped bees of that data set.
#   Groups: genomic inbreeding (G diagonal - 1) of queens, DPQs/DPCs and workers; genomic relationship (G off-diagonal)
#   of queen-queen, DPQ-DPQ, queen-DPQ, queen-own worker, workers of the same queen, workers of different queens.
#
# Part 2 - every generation of the step-0 founder simulation (SimRep<r>/Pipeline/0_FounderPop_inbred.RData):
#   generation 1 = the 30 founder queens, generations 2-10 = after 1-9 rounds of bee mating (30 queens each), then the
#   4 DPQs. Step 0 saved genotypes only for generation 10 and the DPQs, but it ran with trackPed + trackRec, so every
#   queen is rebuilt exactly from the founder haplotypes (SP$ibdHaplo: which founder haplotype she carries at each
#   locus); the script stops unless the rebuilt generation-10 queens and DPQs equal the saved genotypes.
#   Genomic relationships: SIMplyBee::calcBeeGRMIbs (VanRaden) on the same QC'd array as Part 1 (default 2K; true
#   genotypes, no genotyping error), centred on the founders' allele frequencies, so values are comparable across
#   generations. Queen-DPQ = the 8 study queens (generation-10 queens 3-10, as in step 1) with the DPQs.
#   The summary also has the values on all 51,200 segregating sites.
#   The relatedness stored in those files (object 'inbreeding') is NOT used: step 0 (commit 8f32d88) computed it with
#   Gmatrix(maf = baseAF), but maf is a minor-allele-frequency threshold, so each group was centred on its own allele
#   frequencies (queen pairs ~ -1/29 in every generation, DPQ self-relationship ~0.35).
#
# Output: <workingDir>/Outputs_Relatedness/
#   Relatedness_real_vs_sim.png              Part 1, values pooled over replicates
#   Relatedness_real_vs_sim_summary.csv      Part 1, n / mean / sd / median per group, and the spread of the replicate means
#   Relatedness_real_queens_DPCs.csv         Part 1, inbreeding of every real queen and DPC (to spot outliers)
#   Relatedness_between_groups_perRep.png    Part 1, queen-queen / DPQ-DPQ / queen-DPQ pairs, real and each replicate
#   Relatedness_between_groups_perRep.csv    the same, n / mean / sd / min / max per data set
#   Relatedness_by_generation.png            Part 2, one box per generation (pooled over replicates) + the DPQs
#   Relatedness_by_generation_summary.csv    Part 2, per marker set (array / all segregating sites) and group
#   Relatedness_study_bees_popBase_summary.csv  right-hand block of the Part 2 plot: study queens and DPQs/DPCs centred on
#                                            the whole genotyped population (sim: all generation-10 bees = 30 queens,
#                                            4 DPQs, 240 workers; real: all 283 bees passing sample QC)
#
# Usage: Rscript 0a_Compare_real_sim_data_relatedness.R <workingDir> [nRep=10] [array=4] [GE=WithGE]
#######################################################################################################################
rm(list = ls())
suppressMessages({
  library(AGHmatrix)
  library(SIMplyBee)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript 0a_Compare_real_sim_data_relatedness.R <workingDir> [nRep=10] [array=4] [GE=WithGE]")
workingDir <- args[1]
nRep <- if (length(args) >= 2) as.integer(args[2]) else 10
arr <- if (length(args) >= 3) args[3] else "4"
GE <- if (length(args) >= 4) args[4] else "WithGE"
if (!arr %in% as.character(1:5)) stop("array must be 1-5")
if (!GE %in% c("NoGE", "WithGE")) stop("GE must be NoGE or WithGE")
arrName <- c("1" = "16", "2" = "160", "3" = "800", "4" = "2K", "5" = "50K")[[arr]]
outDir <- file.path(workingDir, "Outputs_Relatedness")
dir.create(outDir, showWarnings = FALSE)

#---- Helpers ----
# VanRaden G, the same call as for the real data in the step-0 working copy (Gmatrix's progress text is dropped)
vanraden <- function(M) {
  invisible(capture.output(G <- Gmatrix(SNPmatrix = M, missingValue = -9, ploidy = 2)))
  G
}

# VanRaden G for the rows of M (0/1/2, NA = missing), centred on given allele frequencies p (from any set of bees).
# Missing genotypes contribute 0 after centring. (Gmatrix cannot take external frequencies; with missing data its own
# frequencies are slightly off - it mean-imputes first and counts imputed bees only in the denominator - up to 0.02 in G.)
vanraden_p <- function(M, p) {
  keep <- p > 0 & p < 1
  Z <- sweep(M[, keep, drop = FALSE], 2, 2 * p[keep]); Z[is.na(Z)] <- 0
  tcrossprod(Z) / (2 * sum(p[keep] * (1 - p[keep])))
}

# PLINK .ped (alleles 1/2, 0 = missing) -> 0/1/2 matrix with -9 for missing, rows named by IID
read_ped012 <- function(f) {
  p <- read.table(f, colClasses = "character")
  a <- as.matrix(p[, -(1:6)])
  a1 <- a[, seq(1, ncol(a), 2)]
  a2 <- a[, seq(2, ncol(a), 2)]
  M <- (a1 == "2") + (a2 == "2") + 0
  M[a1 == "0" | a2 == "0"] <- -9
  rownames(M) <- p$V2
  M
}

# One row per individual (diagonal - 1 = genomic inbreeding) and per pair (off-diagonal), with its group.
# role: id -> "queen", "dpc" or "worker"; mother: worker id -> queen id. Pairs not listed below are dropped.
classify <- function(G, role, mother) {
  ids <- rownames(G)
  idx <- which(upper.tri(G, diag = TRUE), arr.ind = TRUE)
  i <- ids[idx[, 1]]; j <- ids[idx[, 2]]; v <- G[idx]
  ri <- unname(role[i]); rj <- unname(role[j])
  self <- i == j
  pair <- paste(pmin(ri, rj), pmax(ri, rj), sep = "-")
  grp <- rep(NA_character_, length(v))
  grp[self] <- c(queen = "Queens", dpc = "DPQs / DPCs", worker = "Workers")[ri[self]]
  grp[!self & pair == "queen-queen"] <- "Queen-queen"
  grp[!self & pair == "dpc-dpc"] <- "DPQ-DPQ"
  grp[!self & pair == "dpc-queen"] <- "Queen-DPQ"
  ww <- !self & pair == "worker-worker"
  grp[ww] <- ifelse(mother[i[ww]] == mother[j[ww]], "Workers, same queen", "Workers, different queens")
  qw <- which(!self & pair == "queen-worker")
  qid <- ifelse(ri[qw] == "queen", i[qw], j[qw]); wid <- ifelse(ri[qw] == "queen", j[qw], i[qw])
  grp[qw] <- ifelse(unname(mother[wid]) == qid, "Queen-own worker", NA)
  out <- data.frame(id1 = i, id2 = j, Measure = ifelse(self, "Genomic inbreeding (G diagonal - 1)",
                                                        "Genomic relationship (G off-diagonal)"),
                    group = grp, value = ifelse(self, v - 1, v))
  out[!is.na(out$group), ]
}
group_levels <- c("Queens", "DPQs / DPCs", "Workers", "Queen-queen", "DPQ-DPQ", "Queen-DPQ", "Queen-own worker",
                  "Workers, same queen", "Workers, different queens")
cols <- c(Real = "#e07b00", Simulated = "#1f5ec4")

#######################################################################################################################
#**** Part 1: real vs simulated, like for like ****
#######################################################################################################################
print("Part 1: real data")
real_raw <- read.table(file.path(workingDir, "Real_data/Data/Slov_fM_QC.raw"), header = TRUE, check.names = FALSE)
M <- as.matrix(real_raw[, -(1:6)])
M[is.na(M) | M == 9] <- -9   # missing is coded 9 in this file (AlphaAssign's format), NA in a plain PLINK .raw
if (!all(M %in% c(0, 1, 2, -9))) stop("Unexpected genotype codes in Slov_fM_QC.raw")
rownames(M) <- real_raw$IID
meta <- read.csv(file.path(workingDir, "Real_data/Data/SNP_samples_2022.csv"))
role_r <- setNames(meta$biotype[match(rownames(M), meta$snp_id)], rownames(M))
if (anyNA(role_r) || !all(role_r %in% c("queen", "dpc", "worker"))) stop("Real IDs without a queen/dpc/worker biotype")
ped_r <- read.csv(file.path(workingDir, "Real_data/Data/Real_Data_pedigree.csv"), colClasses = "character")
mother_r <- setNames(ped_r$MID, ped_r$ID)
print(table(role_r))
rel <- cbind(Data = "Real", Rep = NA_integer_, classify(vanraden(M), role_r, mother_r))
real_ids <- rel %>% filter(group %in% c("Queens", "DPQs / DPCs")) %>%
  transmute(id = id1, role = group, inbreeding = round(value, 3)) %>% arrange(role, desc(inbreeding))
write.csv(real_ids, file.path(outDir, "Relatedness_real_queens_DPCs.csv"), row.names = FALSE)
print(real_ids)

print(paste0("Part 1: simulated data, ", GE, " ", arrName, " array, ", nRep, " replicates"))
for (r in seq_len(nRep)) {
  repDir <- file.path(workingDir, paste0("SimRep", r))
  ped_s <- read.csv(file.path(repDir, "Data/worker_pedigree.csv"), colClasses = "character")
  role_s <- c(setNames(rep("queen", length(unique(ped_s$mother))), unique(ped_s$mother)),
              setNames(rep("dpc", length(unique(ped_s$dpc))), unique(ped_s$dpc)),
              setNames(rep("worker", nrow(ped_s)), ped_s$id))
  Ms <- read_ped012(file.path(repDir, paste0("Data/Sim_", GE, "/SNP_", arr, "_", GE, "_QC.ped")))
  Ms <- Ms[rownames(Ms) %in% names(role_s), ]
  rel <- rbind(rel, cbind(Data = "Simulated", Rep = r, classify(vanraden(Ms), role_s, setNames(ped_s$mother, ped_s$id))))
  print(paste0("  SimRep", r, ": ", nrow(Ms), " bees, ", ncol(Ms), " SNPs"))
}
rel$group <- factor(rel$group, levels = group_levels)

rep_means <- rel %>% filter(Data == "Simulated") %>% group_by(Measure, group, Rep) %>%
  summarise(m = mean(value), .groups = "drop") %>% group_by(Measure, group) %>%
  summarise(rep_mean_min = min(m), rep_mean_max = max(m), rep_mean_sd = sd(m), .groups = "drop")
summary1 <- rel %>% group_by(Measure, group, Data) %>%
  summarise(n = n(), mean = mean(value), sd = sd(value), median = median(value), .groups = "drop") %>%
  left_join(rep_means %>% mutate(Data = "Simulated"), by = c("Measure", "group", "Data")) %>%
  arrange(Measure, group, Data)
write.csv(summary1, file.path(outDir, "Relatedness_real_vs_sim_summary.csv"), row.names = FALSE)
print(as.data.frame(summary1 %>% select(group, Data, n, mean, sd, rep_mean_min, rep_mean_max)), digits = 3)

p1 <- ggplot(rel, aes(group, value, fill = Data)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_boxplot(outlier.size = 0.4, outlier.alpha = 0.4, width = 0.65, position = position_dodge(0.75), linewidth = 0.35) +
  stat_summary(aes(group = Data), fun = mean, geom = "point", shape = 23, size = 2, colour = "black",
               position = position_dodge(0.75), show.legend = FALSE) +
  facet_grid(. ~ Measure, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = cols, labels = c(Real = "Real (QC'd, 1,658 SNPs)",
                                              Simulated = paste0("Simulated (", nRep, " replicates, ", GE, ", ", arrName, " array)"))) +
  labs(x = NULL, y = "VanRaden genomic relationship",
       caption = "Same estimator for both: AGHmatrix::Gmatrix (VanRaden), allele frequencies from all genotyped bees of the data set.\nBoxes = values pooled over individuals or pairs (simulated: over all replicates); diamonds = means. DPQs (sim) correspond to the DPCs (real).") +
  theme_bw(base_size = 12) +
  theme(legend.position = "top", legend.title = element_blank(), axis.text.x = element_text(angle = 30, hjust = 1),
        panel.grid.minor = element_blank())
ggsave(file.path(outDir, "Relatedness_real_vs_sim.png"), p1, width = 12, height = 6.5, dpi = 300, bg = "white")

#---- Part 1b: relationships between queens and DPQs, real data and each replicate separately (off-diagonal only) ----
between_levels <- c("Queen-queen", "DPQ-DPQ", "Queen-DPQ")
between <- rel %>% filter(group %in% between_levels) %>%
  mutate(Dataset = factor(ifelse(Data == "Real", "Real", as.character(Rep)), levels = c("Real", as.character(seq_len(nRep)))),
         group = factor(as.character(group), levels = between_levels))
per_rep <- between %>% group_by(group, Data, Dataset) %>%
  summarise(n = n(), mean = mean(value), sd = sd(value), min = min(value), max = max(value), .groups = "drop")
write.csv(per_rep, file.path(outDir, "Relatedness_between_groups_perRep.csv"), row.names = FALSE)
print(as.data.frame(per_rep), digits = 3)

p1b <- ggplot(between, aes(Dataset, value, fill = Data)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_hline(data = per_rep %>% filter(Data == "Real"), aes(yintercept = mean),
             colour = cols[["Real"]], linetype = "dashed", linewidth = 0.4) +
  geom_boxplot(width = 0.65, linewidth = 0.35, alpha = 0.5, outlier.size = 0.8, outlier.alpha = 0.6) +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 2, colour = "black", fill = "white", show.legend = FALSE) +
  facet_wrap(~ group, nrow = 1, labeller = as_labeller(c("Queen-queen" = "Queen - queen",
                                                         "DPQ-DPQ" = "DPQ - DPQ (real: DPC - DPC)",
                                                         "Queen-DPQ" = "Queen - DPQ (real: queen - DPC)"))) +
  scale_fill_manual(values = cols, labels = c(Real = "Real (QC'd, 1,658 SNPs)",
                                              Simulated = paste0("Simulated (", GE, ", ", arrName, " array)"))) +
  labs(x = "Data set (Real, then simulated replicates 1-10)", y = "VanRaden genomic relationship (G off-diagonal)",
       caption = paste0("AGHmatrix::Gmatrix (VanRaden), allele frequencies from all genotyped bees of each data set (real or replicate).\n",
                        "Boxes = pairs (per data set: 28 queen pairs, 6 DPQ pairs, 32 queen-DPQ pairs); diamonds = means; dashed line = real mean.")) +
  theme_bw(base_size = 12) +
  theme(legend.position = "top", legend.title = element_blank(), panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank())
ggsave(file.path(outDir, "Relatedness_between_groups_perRep.png"), p1b, width = 13, height = 5.5, dpi = 300, bg = "white")

#######################################################################################################################
#**** Part 2: queens of every generation of the step-0 founder simulation, rebuilt from the IBD tracking ****
#######################################################################################################################
print(paste0("Part 2: queens of generations 1-10 + DPQs (rebuilt from step-0 IBD tracking), founder allele frequencies"))
gens <- list()
# Right-hand block of the plot: the study queens and DPQs/DPCs centred on the whole genotyped population.
# Real: all 283 bees that passed sample QC (Slov_fM_QC_allInd = the 253 analysed + the 30 workers of queen B0003710,
# which failed QC; same 1,658 markers). The 5 bees that failed sample QC are not used (DPC B0003549's genotypes are faulty).
real_all <- read_ped012(file.path(workingDir, "Real_data/Data/Slov_fM_QC_allInd.ped")); real_all[real_all == -9] <- NA
ids_r <- names(role_r)[role_r %in% c("queen", "dpc")]
if (!all(ids_r %in% rownames(real_all))) stop("Real queens/DPCs missing from Slov_fM_QC_allInd")
own_pop <- list(real = cbind(Data = "Real", Rep = NA_integer_,
                             classify(vanraden_p(real_all[ids_r, ], colMeans(real_all, na.rm = TRUE) / 2), role_r[ids_r], character(0))))
print(paste0("  Real population base: ", nrow(real_all), " bees, ", ncol(real_all), " SNPs"))
for (r in seq_len(nRep)) {
  repDir <- file.path(workingDir, paste0("SimRep", r))
  e <- new.env()
  load(file.path(repDir, "Pipeline/0_FounderPop_inbred.RData"), envir = e)
  SP <- e$SP
  if (!isTRUE(SP$isTrackRec)) stop("SimRep", r, ": step 0 ran without trackRec, generations cannot be rebuilt")
  ped <- SP$pedigree
  isDrone <- ped[, "mother"] != 0 & ped[, "father"] == ped[, "mother"]
  hasDrones <- seq_len(nrow(ped)) %in% ped[isDrone, "mother"]
  # Queens per generation: 1 = founders (no parents); 2-9 = daughters of the previous generation's queens that produced
  # drones themselves (step 0 created a few extra virgin queens that were not kept and have no offspring);
  # 10 = basePop as saved by step 0 (only its first queen produced drones, for the DPQs' fathers)
  Q <- list(which(ped[, "mother"] == 0 & ped[, "father"] == 0))
  for (g in 2:9) Q[[g]] <- which(ped[, "mother"] %in% Q[[g - 1]] & !isDrone & hasDrones)
  Q[[10]] <- as.integer(e$basePop@iid)
  if (any(lengths(Q) != 30)) stop("SimRep", r, ": expected 30 queens per generation, got ", paste(lengths(Q), collapse = " "))
  if (!all(ped[Q[[10]], "mother"] %in% Q[[9]])) stop("SimRep", r, ": generation-10 queens are not daughters of generation 9")
  dpq <- as.integer(e$DPQs@iid)

  # Rebuild genotypes: founder haplotype rows are in IBD-code order (founder 1 hap 1, founder 1 hap 2, ...)
  Hf <- pullSegSiteHaplo(e$founderGenomes, simParam = SP)
  rebuild <- function(iids) {
    I <- AlphaSimR:::createIbdMat(ibd = SP$ibdHaplo(iids), chr = seq_len(e$basePop@nChr), nLoci = e$basePop@nLoci,
                                  ploidy = 2L, nThreads = 1L)
    H <- matrix(Hf[cbind(as.vector(I), rep(seq_len(ncol(I)), each = nrow(I)))], nrow = nrow(I))
    G <- H[seq(1, nrow(H), 2), , drop = FALSE] + H[seq(2, nrow(H), 2), , drop = FALSE]
    dimnames(G) <- list(as.character(iids), colnames(Hf))
    G
  }
  geno <- rbind(do.call(rbind, lapply(Q, rebuild)), rebuild(dpq))
  if (!identical(colnames(Hf), colnames(e$basePop_geno)) ||
      !all(geno[as.character(Q[[10]]), ] == e$basePop_geno) || !all(geno[as.character(dpq), ] == e$DPQ_geno))
    stop("SimRep", r, ": rebuilt generation-10 queens / DPQs differ from the genotypes saved by step 0")
  baseAF <- colMeans(geno[as.character(Q[[1]]), ]) / 2
  if (!isTRUE(all.equal(unname(baseAF), unname(e$baseAF)))) stop("SimRep", r, ": founder allele frequencies differ from baseAF")

  lab <- c(rep(as.character(1:10), each = 30), rep("DPQs", length(dpq)))
  study <- as.character(e$basePop@iid[3:10])   # the 8 queens step 1 mated at the mating station
  chip <- read.table(file.path(repDir, paste0("Data/Sim_", GE, "/SNP_", arr, "_", GE, "_QC.map")), colClasses = "character")$V2
  if (!all(chip %in% colnames(geno))) stop("SimRep", r, ": array markers missing from the segregating sites")
  sets <- setNames(list(chip, colnames(geno)), c(paste0(arrName, " array (", GE, " QC)"), "All segregating sites"))
  for (s in names(sets)) {
    m <- sets[[s]]
    G <- calcBeeGRMIbs(x = geno[, m], sex = rep("F", nrow(geno)), alleleFreq = baseAF[m])
    idx <- which(upper.tri(G, diag = TRUE), arr.ind = TRUE)
    a <- lab[idx[, 1]]; b <- lab[idx[, 2]]; self <- idx[, 1] == idx[, 2]
    ida <- rownames(G)[idx[, 1]]; idb <- rownames(G)[idx[, 2]]
    grp <- ifelse(self, a,
                  ifelse(a == b, ifelse(a == "DPQs", "DPQ-DPQ", a),
                         ifelse((a == "DPQs" & idb %in% study) | (b == "DPQs" & ida %in% study), "Queen-DPQ", NA)))
    gens[[paste(r, s)]] <- data.frame(Rep = r, Markers = s, nSNP = length(m),
                                      Measure = ifelse(self, "Genomic inbreeding (G diagonal - 1)", "Genomic relationship (G off-diagonal)"),
                                      group = grp, value = ifelse(self, G[idx] - 1, G[idx]))[!is.na(grp), ]
  }
  # Right-hand block: study queens + DPQs centred on all bees of generation 10 = the 30 generation-10 queens, the 4 DPQs and
  # the 240 workers. Study bees: the Part-1 genotypes (array, GE); the 22 generation-10 queens not used in step 1 have no
  # array genotypes, so their true genotypes at the same markers are used (ped dosage = AlphaSimR dosage, checked on NoGE).
  ped_s <- read.csv(file.path(repDir, "Data/worker_pedigree.csv"), colClasses = "character")
  qs <- unique(ped_s$mother); ds <- unique(ped_s$dpc)
  if (!setequal(qs, e$basePop@id[3:10]) || !setequal(ds, e$DPQs@id)) stop("SimRep", r, ": study queens/DPQs do not match step 0")
  Ms <- read_ped012(file.path(repDir, paste0("Data/Sim_", GE, "/SNP_", arr, "_", GE, "_QC.ped"))); Ms[Ms == -9] <- NA
  colnames(Ms) <- chip
  others <- setdiff(e$basePop@id, qs)
  base10 <- rbind(Ms[rownames(Ms) %in% c(qs, ds, ped_s$id), ],
                  e$basePop_geno[match(others, e$basePop@id), chip, drop = FALSE])
  if (nrow(base10) != 30 + length(ds) + nrow(ped_s)) stop("SimRep", r, ": generation-10 base has ", nrow(base10), " bees")
  own_pop[[paste0("rep", r)]] <- cbind(Data = "Simulated", Rep = r,
                                       classify(vanraden_p(base10[c(qs, ds), ], colMeans(base10, na.rm = TRUE) / 2),
                                                setNames(c(rep("queen", length(qs)), rep("dpc", length(ds))), c(qs, ds)), character(0)))
  print(paste0("  SimRep", r, ": queens per generation rebuilt and checked; ", length(chip), " array SNPs; ",
               nrow(base10), " generation-10 bees as population base"))
  rm(e, SP, geno, G)
}
gens <- bind_rows(gens) %>%
  mutate(group = factor(group, levels = c(as.character(1:10), "DPQs", "DPQ-DPQ", "Queen-DPQ")))
summary2 <- gens %>% group_by(Markers, Measure, group) %>%
  summarise(n = n(), mean = mean(value), sd = sd(value), median = median(value), .groups = "drop") %>%
  left_join(gens %>% group_by(Markers, Measure, group, Rep) %>% summarise(m = mean(value), .groups = "drop") %>%
              group_by(Markers, Measure, group) %>% summarise(rep_mean_min = min(m), rep_mean_max = max(m), .groups = "drop"),
            by = c("Markers", "Measure", "group"))
write.csv(summary2, file.path(outDir, "Relatedness_by_generation_summary.csv"), row.names = FALSE)
print(as.data.frame(summary2 %>% select(Markers, Measure, group, n, mean, sd, rep_mean_min, rep_mean_max)), digits = 3)

plotSet <- names(sets)[1]
# Right-hand block: the real data have no founder base, so they are shown next to the simulated study bees computed the
# same way (Part 1: each data set centred on its own genotyped sample) - like for like within that block only.
own_lab <- function(g, d) {
  real <- d == "Real"
  lab <- c("Queens" = "Queens", "DPQs / DPCs" = "DPQs", "Queen-queen" = "Queen-\nqueen", "DPQ-DPQ" = "DPQ-\nDPQ",
           "Queen-DPQ" = "Queen-\nDPQ")[as.character(g)]
  lab[real] <- gsub("DPQ", "DPC", lab[real])
  paste0(lab, "\n(", ifelse(real, "real", "sim"), ")")
}
own_levels <- c("Queens\n(sim)", "Queens\n(real)", "DPQs\n(sim)", "DPCs\n(real)",
                "Queen-\nqueen\n(sim)", "Queen-\nqueen\n(real)", "DPQ-\nDPQ\n(sim)", "DPC-\nDPC\n(real)",
                "Queen-\nDPQ\n(sim)", "Queen-\nDPC\n(real)")
own_pop <- bind_rows(own_pop)
summary_pop <- own_pop %>% group_by(Measure, group, Data) %>%
  summarise(n = n(), mean = mean(value), sd = sd(value), median = median(value), .groups = "drop") %>%
  left_join(own_pop %>% filter(Data == "Simulated") %>% group_by(Measure, group, Rep) %>% summarise(m = mean(value), .groups = "drop") %>%
              group_by(Measure, group) %>% summarise(rep_mean_min = min(m), rep_mean_max = max(m), .groups = "drop") %>%
              mutate(Data = "Simulated"), by = c("Measure", "group", "Data"))
write.csv(summary_pop, file.path(outDir, "Relatedness_study_bees_popBase_summary.csv"), row.names = FALSE)
print("Study queens and DPQs/DPCs, centred on the whole genotyped population:")
print(as.data.frame(summary_pop %>% select(group, Data, n, mean, sd, rep_mean_min, rep_mean_max)), digits = 3)
own <- own_pop %>% transmute(Rep, Measure, Data, value, group = own_lab(group, Data))
gen_levels <- c(as.character(1:10), "DPQs", "DPQ-DPQ", "Queen-DPQ")
plotdat <- bind_rows(gens %>% filter(Markers == plotSet) %>% transmute(Rep, Measure, Data = "Simulated", value, group = as.character(group)),
                     own) %>%
  mutate(group = factor(group, levels = c(gen_levels, own_levels)))
# block borders (generations | DPQs | own-sample block) and block titles, per panel
nFounderBlock <- c("Genomic inbreeding (G diagonal - 1)" = 11, "Genomic relationship (G off-diagonal)" = 12)
nOwnBlock <- c("Genomic inbreeding (G diagonal - 1)" = 4, "Genomic relationship (G off-diagonal)" = 6)
vlines <- data.frame(Measure = rep(names(nFounderBlock), each = 2),
                     x = c(10.5, nFounderBlock[1] + 0.5, 10.5, nFounderBlock[2] + 0.5), type = rep(c("gen", "block"), 2))
titles <- data.frame(Measure = rep(names(nFounderBlock), each = 2),
                     x = c((1 + nFounderBlock[1]) / 2, nFounderBlock[1] + (1 + nOwnBlock[1]) / 2,
                           (1 + nFounderBlock[2]) / 2, nFounderBlock[2] + (1 + nOwnBlock[2]) / 2),
                     label = rep(c("Simulated founder population, centred on the founders' allele frequencies",
                                   "Study bees, centred on the whole genotyped population"), 2))

p2 <- ggplot(plotdat, aes(group, value, fill = Data)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_vline(data = vlines, aes(xintercept = x, linetype = type), colour = "grey40", linewidth = 0.35, show.legend = FALSE) +
  scale_linetype_manual(values = c(gen = "dashed", block = "solid")) +
  geom_boxplot(alpha = 0.5, outlier.size = 0.4, outlier.alpha = 0.4, width = 0.65, linewidth = 0.35) +
  stat_summary(aes(group = interaction(group, Rep)), fun = mean, geom = "point", size = 1, colour = "black", alpha = 0.6,
               position = position_jitter(width = 0.15, height = 0, seed = 1), show.legend = FALSE) +
  geom_text(data = titles, aes(x = x, y = Inf, label = label), inherit.aes = FALSE, vjust = 1.6, size = 3.3, colour = "grey25") +
  facet_wrap(~ Measure, ncol = 1, scales = "free") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.14))) +
  scale_fill_manual(values = cols, labels = c(Real = "Real (QC'd, 1,658 SNPs)",
                                              Simulated = paste0("Simulated (", plotSet, ", ", nRep, " replicates)"))) +
  labs(x = "Left: generation of the founder simulation (1 = founders; 2-10 = after 1-9 rounds of bee mating), then the 4 DPQs.   Right: the 8 study queens and 4 DPQs / DPCs",
       y = "VanRaden genomic relationship",
       caption = paste0("Left: SIMplyBee::calcBeeGRMIbs on the ", plotSet, " markers, true genotypes of every generation rebuilt from the step-0 IBD tracking;\n",
                        "boxes = queens (30 per generation) or queen pairs (435) pooled over replicates; dots = replicate means; Queen-DPQ = the 8 study queens with the 4 DPQs.\n",
                        "Right: VanRaden G with allele frequencies from the whole genotyped population - sim: all generation-10 bees (30 queens, 4 DPQs, 240 workers; ", GE, " ", arrName, " array,\n",
                        "the 22 queens not in the study with true genotypes); real: all 283 bees passing sample QC (1,658 SNPs). ",
                        "The two blocks have different bases and are not comparable with each other.")) +
  theme_bw(base_size = 12) +
  theme(legend.position = "top", legend.title = element_blank(), panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(), axis.text.x = element_text(size = 8.5))
ggsave(file.path(outDir, "Relatedness_by_generation.png"), p2, width = 14, height = 9, dpi = 300, bg = "white")

print(paste("Written to", outDir))
