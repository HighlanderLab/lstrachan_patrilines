suppressMessages(library(sequoia))
rep <- "/home/jana/mb_elixir/Projects/Honeybee_patriline_paper/SimRep1"
ped <- read.csv(file.path(rep, "Data/worker_pedigree.csv"))
a <- read.table(file.path(rep, "Data/Sim_NoGE/SNP_5_NoGE_QC_RecodeA.raw"), header = TRUE)
G5 <- as.matrix(a[, 7:ncol(a)]); G5[G5 == 9] <- NA; rownames(G5) <- a$IID
LH <- rbind(data.frame(ID = ped$id, Sex = 1, BirthYear = 2024),
            data.frame(ID = unique(ped$mother), Sex = 1, BirthYear = 2023),
            data.frame(ID = unique(ped$dpc), Sex = 2, BirthYear = 2023))
for (k in as.integer(commandArgs(TRUE))) {
  set.seed(k); G <- G5[, sort(sample(ncol(G5), k))]
  t0 <- Sys.time()
  o <- suppressMessages(sequoia(GenoM = G, LifeHistData = LH, Module = "par", Plot = FALSE, quiet = TRUE))
  p <- o$PedigreePar[match(ped$id, o$PedigreePar$id), ]
  cat(sprintf("%6d random SNPs of the 50k panel: dams %3d (correct %3d), sires %3d (correct %3d) of 240 workers; %.1f min\n",
      k, sum(!is.na(p$dam)), sum(p$dam == ped$mother, na.rm = TRUE), sum(!is.na(p$sire)), sum(p$sire == ped$dpc, na.rm = TRUE),
      as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
