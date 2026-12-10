# Usage: Rscript run_one.R <old|new> <route1|route2> <NoGE_SNP50k|WithGE_SNP50k> <SimRepDir> <outDir>
a <- commandArgs(TRUE); ver <- a[1]; route <- a[2]; dt <- a[3]; repDir <- a[4]; out <- a[5]
load(file.path(repDir, "Pipeline/5_Haplotype_ParentAssignments.RData"))
source(file.path(out, paste0("functions_", ver, ".R")))
invisible(capture.output({
if (route == "route1") {
  ped <- if (dt == "NoGE_SNP50k") Rec_pedigree_50k_NoGE_filtered else Rec_pedigree_50k_WithGE_filtered
  res <- Route1_flipping(perfect_haplotypes = FALSE, pedigree = ped, method = "power_mean", Data_type = dt)
  fl <- res$results_flipped
} else {
  wp <- Worker_pedigree; wp$dpc <- 0
  res <- Route2_flipping(perfect_haplotypes = FALSE, pedigree = wp, method = "power_mean", Data_type = dt)
  fl <- res$phased_results_flipped
}
}))
fl <- as.matrix(fl)
ids <- unique(sub("_(maternal|paternal)$", "", rownames(fl)))
chr <- sub("_.*", "", colnames(fl))
rows <- list()
for (id in ids) {
  pat <- fl[paste0(id, "_paternal"), ]; mat <- fl[paste0(id, "_maternal"), ]
  tp <- true_haplotypes[paste0(id, "_2"), colnames(fl)]; tm <- true_haplotypes[paste0(id, "_1"), colnames(fl)]
  for (c in unique(chr)) {
    k <- chr == c
    het <- k & tm != tp  # only markers where the worker's true haplotypes differ are informative
    rows[[length(rows) + 1]] <- data.frame(id = id, chr = c, nInf = het |> sum(),
      correct = mean(pat[het] == tp[het]))
  }
}
d <- do.call(rbind, rows); names(d)[3] <- "nHet"
saveRDS(list(res = res, acc = d), file.path(out, paste0(ver, "_", route, "_", dt, ".rds")))
cat(ver, route, dt, ": worker-chr", nrow(d), " mean frac paternal correct", round(mean(d$correct, na.rm=TRUE),4),
    " frac chr labelled right (>0.5)", round(mean(d$correct > 0.5, na.rm=TRUE),4), "\n")
