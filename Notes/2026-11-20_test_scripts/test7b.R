a <- commandArgs(TRUE); fun_file <- a[1]; label <- a[2]; repDir <- a[3]; outRds <- a[4]
suppressMessages(library(dplyr))
load(file.path(repDir, "Pipeline/5_Haplotype_ParentAssignments.RData"))
Sim_pedigree_mat <- read.csv("/home/jana/mb_elixir/Projects/Honeybee_patriline_paper/SimRep1/Data/worker_pedigree.csv")
Sim_pedigree_mat <- Sim_pedigree_mat[Sim_pedigree_mat$mother %in% unique(Sim_pedigree_mat$mother)[1:3], ]  # 3 queens
source(fun_file)
fh <- true_haplotypes[rownames(true_haplotypes) %in% paste0(Sim_pedigree_mat$father, "_1"), ]
rownames(fh) <- sub("_1$", "_paternal", rownames(fh))
tr <- Route1_SimTrue$real_results_flipped; colnames(tr) <- colnames(true_haplotypes)
ds <- list(SimTrue = list(r = tr, rp = NULL), WithGE_50k = list(r = Route1_WithGE_SNP50k$results_flipped, rp = Rec_pedigree_50k_WithGE_filtered))
out <- list()
invisible(capture.output({
for (d in names(ds)) {
  out[[paste0("PatSis_", d)]] <- run_sister_clustering_tests(ds[[d]]$r, c(0.95, 0.85), Sim_pedigree_mat, ds[[d]]$rp, simulated = TRUE, data_type = d, haplo_assignment_type = "x")
  out[[paste0("PatFatSis_", d)]] <- run_paternity_tests(ds[[d]]$r, c(0.95, 0.85), c(1, 0.9), fh, Sim_pedigree_mat, ds[[d]]$rp, data_type = d, haplo_assignment_type = "x")
}
}, type = "output"))
saveRDS(out, outRds)
for (k in names(out)) for (th in names(out[[k]])) {
  r <- out[[k]][[th]]
  if (is.character(r)) { cat(sprintf("%s %-22s %-12s %s\n", label, k, th, r)); next }
  np <- r$nPaternity; wa <- r$worker_assignments
  est <- if ("num_sister_groups_estimated" %in% names(np)) np$num_sister_groups_estimated else np$num_fathers_estimated
  act <- if ("actual_number_fathers" %in% names(np)) np$actual_number_fathers else np$num_fathers_actual
  cat(sprintf("%s %-22s %-12s patrilines est/actual %4d/%4d  |est-act| %5.2f  worker rows %d, distinct workers %d%s\n",
      label, k, th, sum(est), sum(act), mean(abs(est - act)), nrow(wa), length(unique(wa$worker_id)),
      if ("assigned_father" %in% names(wa)) sprintf("  | to true father %d", sum(wa$assigned_father == wa$actual_father, na.rm = TRUE)) else ""))
}
