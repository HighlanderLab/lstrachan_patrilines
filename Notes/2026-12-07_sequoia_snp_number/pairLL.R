suppressMessages(library(sequoia))
rep <- "/home/jana/mb_elixir/Projects/Honeybee_patriline_paper/SimRep1"
ped <- read.csv(file.path(rep, "Data/worker_pedigree.csv"))
readG <- function(n) { a <- read.table(file.path(rep, sprintf("Data/Sim_NoGE/SNP_%d_NoGE_QC_RecodeA.raw", n)), header = TRUE)
  g <- as.matrix(a[, 7:ncol(a)]); g[g == 9] <- NA; rownames(g) <- a$IID; g }
LH <- rbind(data.frame(ID = ped$id, Sex = 1, BirthYear = 2024),
            data.frame(ID = unique(ped$mother), Sex = 1, BirthYear = 2023),
            data.frame(ID = unique(ped$dpc), Sex = 2, BirthYear = 2023))
set.seed(1); w <- sample(ped$id, 15)
pairs <- rbind(data.frame(ID1 = w, ID2 = ped$mother[match(w, ped$id)], what = "worker-mother"),
               data.frame(ID1 = w, ID2 = ped$dpc[match(w, ped$id)],    what = "worker-DPC"))
G4 <- readG(4); G5 <- readG(5)
set.seed(2); G5thin <- G5[, sort(sample(ncol(G5), ncol(G4)))]
for (nm in c("G4", "G5thin", "G5")) {
  G <- get(nm)
  r <- suppressMessages(CalcPairLL(Pairs = pairs[, 1:2], GenoM = G, LifeHistData = LH, Plot = FALSE, quiet = TRUE))
  r$what <- pairs$what
  cat(sprintf("\n=== %s (%d SNPs): most likely relationship (TopRel) per true pair type\n", nm, ncol(G)))
  print(table(r$what, r$TopRel))
  ll <- r[, intersect(c("PO","FS","HS","GP","FA","HA","U"), names(r))]
  ll[ll > 0] <- NA  # 222/333/444/777 = impossible / not calculated
  d <- t(apply(ll, 1, function(x) x - max(x, na.rm = TRUE)))
  cat("Median log10 L relative to the best relationship (0 = best):\n")
  a <- aggregate(d, list(pair = r$what), median, na.rm = TRUE); a[-1] <- round(a[-1], 1); print(a)
}
