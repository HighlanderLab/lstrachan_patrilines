load(file.path(commandArgs(TRUE)[1], "Pipeline/5_Haplotype_ParentAssignments.RData"))
ped <- read.csv("/home/jana/mb_elixir/Projects/Honeybee_patriline_paper/SimRep1/Data/worker_pedigree.csv")
fl <- as.matrix(Route1_WithGE_SNP50k$results_flipped); cols <- colnames(fl)
ids <- unique(sub("_(maternal|paternal)$", "", rownames(fl)))
sim <- function(a, b) mean(a == b, na.rm = TRUE)
r <- t(sapply(ids, function(id) {
  f <- ped$father[ped$id == id]
  c(pat_vs_truePat = sim(fl[paste0(id, "_paternal"), ], true_haplotypes[paste0(id, "_2"), cols]),
    pat_vs_trueMat = sim(fl[paste0(id, "_paternal"), ], true_haplotypes[paste0(id, "_1"), cols]),
    mat_vs_trueMat = sim(fl[paste0(id, "_maternal"), ], true_haplotypes[paste0(id, "_1"), cols]),
    truePat_vs_father1 = sim(true_haplotypes[paste0(id, "_2"), cols], true_haplotypes[paste0(f, "_1"), cols]),
    truePat_vs_father2 = sim(true_haplotypes[paste0(id, "_2"), cols], true_haplotypes[paste0(f, "_2"), cols]),
    pat_vs_father1 = sim(fl[paste0(id, "_paternal"), ], true_haplotypes[paste0(f, "_1"), cols]))
}))
cat("Route1 WithGE 50k, Rep 1,", nrow(r), "workers: quantiles (0, 25, 50, 75, 100%)\n")
print(round(t(apply(r, 2, quantile, c(0, .25, .5, .75, 1))), 4))
cat("\nworkers with paternal hap < 0.95 similar to true paternal:", sum(r[, "pat_vs_truePat"] < 0.95), "\n")
cat("father haplotype rows _1 vs _2 identical (drone coded as diploid)?", mean(sapply(unique(ped$father)[1:20], function(f) sim(true_haplotypes[paste0(f, "_1"), ], true_haplotypes[paste0(f, "_2"), ]))), "\n")
