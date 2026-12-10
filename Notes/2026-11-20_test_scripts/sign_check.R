load(file.path(commandArgs(TRUE)[1], "Pipeline/5_Haplotype_ParentAssignments.RData"))
th <- true_haplotypes; ped <- Worker_pedigree
fl <- Route1_SimTrue$real_results_flipped; colnames(fl) <- colnames(th)
res <- t(sapply(ped$id, function(id) {
  m <- th[grep(paste0("^", ped$mother[ped$id == id], "_"), rownames(th)), ]
  ma <- 0.5 * (m[1, ] + m[2, ])
  sapply(c(correct = "maternal", swapped = "paternal"), function(w) {
    d <- as.numeric(fl[paste0(id, "_", w), ]) - ma
    c(nHet = sum(ma == 0.5), fracPlus = mean(d[ma == 0.5] > 0),
      oppPlus = sum(d == 1), oppMinus = sum(d == -1), signed = mean(d))
  })
}))
colnames(res) <- paste(rep(c("correct", "swapped"), each = 5), c("nHet", "fracPlus", "oppPlus", "oppMinus", "signed"), sep = ".")
cat("Per worker (240 workers, true haplotypes, Rep 1): mean [min, max]\n")
for (k in colnames(res)) cat(sprintf("  %-18s %10.4f  [%9.4f, %9.4f]\n", k, mean(res[, k]), min(res[, k]), max(res[, k])))
