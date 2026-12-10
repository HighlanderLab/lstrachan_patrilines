load(file.path(commandArgs(TRUE)[1], "Pipeline/5_Haplotype_ParentAssignments.RData"))
sim <- function(a, b) mean(a == b, na.rm = TRUE)
for (nm in c("Route2_NoGE_SNP50k", "Route2_WithGE_SNP50k")) {
  fl <- as.matrix(get(nm)$phased_results_flipped); cols <- colnames(fl)
  ids <- unique(sub("_(maternal|paternal)$", "", rownames(fl)))
  r <- t(sapply(ids, function(id) c(mat = sim(fl[paste0(id, "_maternal"), ], true_haplotypes[paste0(id, "_1"), cols]),
                                    pat = sim(fl[paste0(id, "_paternal"), ], true_haplotypes[paste0(id, "_2"), cols]))))
  cat(sprintf("%-22s similarity to own true haplotypes, median: maternal %.4f, paternal %.4f | workers < 0.95: %d of %d\n",
      nm, median(r[, "mat"]), median(r[, "pat"]), sum(pmin(r[, "mat"], r[, "pat"]) < 0.95), nrow(r)))
}
