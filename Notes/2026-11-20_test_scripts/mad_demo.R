load(file.path(commandArgs(TRUE)[1], "Pipeline/5_Haplotype_ParentAssignments.RData"))
th <- true_haplotypes
ped <- Worker_pedigree
one <- function(fl, id, par, which) {
  o <- as.numeric(fl[paste0(id, "_", which), ]); cols <- colnames(fl)
  ph <- th[grep(paste0("^", par, "_"), rownames(th)), cols, drop = FALSE]
  pa <- 0.5 * (ph[1, ] + ph[2, ]); d <- o - pa
  c(signed = mean(d), mad = mean(abs(d)), het = mean(pa == 0.5), opp = mean(abs(d) == 1))
}
run <- function(fl, label) {
  ids <- intersect(ped$id, sub("_(maternal|paternal)$", "", rownames(fl)))
  r <- t(sapply(ids, function(id) { p <- ped[ped$id == id, ]
    c(m = one(fl, id, p$mother, "maternal"), sw = one(fl, id, p$mother, "paternal"),
      d = one(fl, id, p$dpc, "paternal")) }))
  cat(sprintf("%-24s n=%d\n", label, nrow(r)))
  for (g in c("m", "sw", "d")) cat(sprintf("   %-34s signed %+.4f  MAD %.4f  (0.5*parent-het %.4f + opposing %.4f)\n",
    c(m = "maternal hap vs mother", sw = "SWAPPED: paternal hap vs mother", d = "paternal hap vs DPC")[g],
    mean(r[, paste0(g, ".signed")]), mean(r[, paste0(g, ".mad")]), 0.5 * mean(r[, paste0(g, ".het")]), mean(r[, paste0(g, ".opp")])))
}
fl <- Route1_SimTrue$real_results_flipped; colnames(fl) <- colnames(th); run(fl, "True haplotypes")
run(as.matrix(Route1_WithGE_SNP50k$results_flipped), "Route1 WithGE 50k")
run(as.matrix(Route1_WithGE_SNP2k$results_flipped), "Route1 WithGE 2k")
