suppressMessages(library(sequoia))
rep <- "/home/jana/mb_elixir/Projects/Honeybee_patriline_paper/SimRep1"
ped <- read.csv(file.path(rep, "Data/worker_pedigree.csv"))
a <- read.table(file.path(rep, "Data/Sim_NoGE/SNP_5_NoGE_QC_RecodeA.raw"), header = TRUE)
G5 <- as.matrix(a[, 7:ncol(a)]); G5[G5 == 9] <- NA; rownames(G5) <- a$IID
k <- as.integer(commandArgs(TRUE)[1]); set.seed(k); G5 <- G5[, sort(sample(ncol(G5), k))]
run <- function(p, label) {
  ids <- c(p$id, unique(ped$mother), unique(ped$dpc))
  LH <- rbind(data.frame(ID = p$id, Sex = 1, BirthYear = 2024),
              data.frame(ID = unique(ped$mother), Sex = 1, BirthYear = 2023),
              data.frame(ID = unique(ped$dpc), Sex = 2, BirthYear = 2023))
  o <- suppressMessages(sequoia(GenoM = G5[as.character(ids), ], LifeHistData = LH, Module = "par", Plot = FALSE, quiet = TRUE))
  q <- o$PedigreePar[match(p$id, o$PedigreePar$id), ]
  cat(sprintf("%-38s %3d workers, %5d SNPs: dams %3d (correct %3d), sires %3d (correct %3d)\n", label, nrow(p), k,
      sum(!is.na(q$dam)), sum(q$dam == p$mother, na.rm = TRUE), sum(!is.na(q$sire)), sum(q$sire == p$dpc, na.rm = TRUE)))
}
set.seed(3); one <- ped[!duplicated(ped$father), ]                       # one worker per drone: no supersisters
two <- ped[ped$father %in% names(which(table(ped$father) >= 2)), ]
two <- do.call(rbind, lapply(split(two, two$father), head, 2))            # supersister pairs only
two <- two[two$father %in% sample(unique(two$father), min(length(unique(two$father)), nrow(one) %/% 2)), ]
run(one, "one worker per drone (no supersisters)")
run(two, "pairs of supersisters (same drone)")
