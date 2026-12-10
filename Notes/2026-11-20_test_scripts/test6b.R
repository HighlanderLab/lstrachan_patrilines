suppressMessages({library(ggplot2); library(cowplot); library(dplyr)})
load(file.path(commandArgs(TRUE)[1], "Pipeline/5_Haplotype_ParentAssignments.RData"))
source(commandArgs(TRUE)[2])
wp <- Worker_pedigree; colnames(wp) <- c("id", "dpc", "mother")
rp <- Rec_pedigree_50k_WithGE_filtered; colnames(rp) <- c("id", "dpc", "mother")
tr <- Route1_SimTrue$real_results_flipped; colnames(tr) <- colnames(true_haplotypes)
invisible(capture.output({
 a <- calculate_gametic_relatedness_R1(tr, true_haplotypes, wp); a$Phasing <- "True"
 b <- calculate_gametic_relatedness_R1(Route1_WithGE_SNP50k$results_flipped, WithGE_SNP50k_PhasedHaplotypes_recPed, rp); b$Phasing <- "Phased_WithGE_50k"
 c2 <- calculate_gametic_relatedness_R2(Route2_WithGE_SNP50k$phased_results_flipped, WithGE_SNP50k_PhasedHaplotypes_matPed, wp); c2$Phasing <- "Phased_WithGE_50k"
}))
r1 <- rbind(a, b); r1$Rep <- 1; c2$Rep <- 1
print(head(b, 3))
cat("\nper-worker signed mean (Mendelian) range by Phasing:\n"); print(aggregate(cbind(Maternal_Mendelian, Dpc_Mendelian) ~ Phasing, r1, range))
# step-8 summary code, as appended to 8_Summarise_MS_simData.R
src <- readLines(commandArgs(TRUE)[3]); k <- grep("^opposing_long <- function", src)
eval(parse(text = src[k:(k + 6)]))
opp <- rbind(opposing_long(r1, "Route1"), opposing_long(c2, "Route2"))
print(opp %>% group_by(Route, Phasing, Path, Rep) %>% summarise(opposing_pct = 100 * sum(n_opposing) / sum(n_hom), .groups = "drop"))
cat("\nper-worker opposing % (Route1 WithGE 50k) quantiles:\n"); print(round(100 * quantile(b$Dpc_opposing_rate, c(0, .25, .5, .75, 1)), 2)); print(round(100 * quantile(b$Maternal_opposing_rate, c(0, .25, .5, .75, 1)), 2))
p1 <- Plotting_Gametic_R1(r1, c("True", "Phased_WithGE_50k"), c("histogram", "density"))
p2 <- Plotting_Gametic_R2(c2, "Phased_WithGE_50k", c("histogram", "density"))
cat("plots ok\n")
