#######################################################################################################################
#*****  9b: Colony's three paternity outputs compared (simulated + real data)  *****
#######################################################################################################################
# Colony writes three different paternities:
#   Pairwise paternity  <prefix>.PairwisePaternity  each worker on its own: best sampled candidate vs "unrelated";
#                       written by every run (identical for PLS and FL runs, checked on all 80 sim data sets)
#   PLS final           <prefix>.Paternity of a pairwise-likelihood-score (PLS) run: sibships reconstructed with the
#                       PLS score, one father per paternal sibship (a candidate or an inferred unsampled male)
#   FL final            <prefix>.Paternity of a full-likelihood (FL) run: sibships reconstructed with the full
#                       likelihood (the result reported in the paper since 2026-12-11)
# The analysis method of every run is read from its Colony input (.dat), so a file is never taken for the wrong method.
#   sim: PLS runs in SimRep<r>/Data/Colony_PLS (SNP1-4) and Data/Colony (SNP5); FL runs in Data/Colony (SNP1-4;
#        SNP5 FL did not finish). Truth: Data/Sequoia/Known_Dpc_simulated_<GE>_SNP<n>.csv
#   real: PLS run in Real_data/Data/Colony_PLS, FL run in Real_data/Data/Colony. No truth: each assignment is checked
#        against the genotypes (opposing homozygotes worker vs DPC in Data/Slov_fM_QC.raw, missing coded 9): a worker
#        clearly fits a DPC when that DPC has <= 1 % opposing loci and the next-best >= 3 x that + 1 percentage point.
# Assigned = the father is a sampled candidate (fathers named *n / #n are unsampled males inferred by Colony).
# Output: <workingDir>/Colony_outputs_comparison.png and Colony_outputs_comparison.csv
#
# Usage: Rscript 9b_Compare_Colony_outputs.R <workingDir> [nRep=10]
#######################################################################################################################
rm(list = ls())
suppressMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript 9b_Compare_Colony_outputs.R <workingDir> [nRep=10]")
workingDir <- args[1]
nRep <- if (length(args) >= 2) as.integer(args[2]) else 10
setwd(workingDir)

out_levels <- c("Pairwise paternity", "PLS final", "FL final")
cols <- c("Pairwise paternity" = "#4E79A7", "PLS final" = "#F28E2B", "FL final" = "#59A14F")
arrays <- c("1" = "16", "2" = "160", "3" = "800", "4" = "2K", "5" = "50K")

colony_method <- function(dat) {  # 0 = PLS, 1 = FL, 2 = FL + PLS
  if (!file.exists(dat)) return(NA_integer_)
  l <- grep("Analysis method", readLines(dat, n = 60), value = TRUE)[1]
  if (is.na(l)) NA_integer_ else as.integer(sub("^\\s*([0-9]+).*", "\\1", l))
}
# Assignments to sampled candidates of one output, or NULL if the file is missing / from the wrong method
read_out <- function(prefix, dat, output) {
  f <- paste0(prefix, if (output == "Pairwise paternity") ".PairwisePaternity" else ".Paternity")
  want <- c("PLS final" = 0L, "FL final" = 1L)[output]
  if (!file.exists(f) || (!is.na(want) && !identical(colony_method(dat), unname(want)))) return(NULL)
  x <- read.csv(f, colClasses = "character", check.names = FALSE)
  if (nrow(x) == 0) return(data.frame(id = character(), sire = character()))
  s <- if (output == "Pairwise paternity") x$CandidateID else x$InferredDad1
  data.frame(id = x$OffspringID, sire = s)[!grepl("^[*#]", s), ]
}

#---- Simulated data ----
sim <- list()
for (r in seq_len(nRep)) for (GE in c("NoGE", "WithGE")) for (n in 1:5) {
  d <- paste0("SimRep", r, "/Data/")
  known <- read.csv(paste0(d, "Sequoia/Known_Dpc_simulated_", GE, "_SNP", n, ".csv"), colClasses = "character")
  known <- known[!is.na(known$sire) & known$sire != "NA", ]
  pls_dir <- if (n == 5) "Colony" else "Colony_PLS"
  srcs <- list("Pairwise paternity" = c(paste0(d, "Colony/", GE, "_SNP", n), paste0(d, "Colony/colony2_SNP", n, "_", GE, ".dat")),
               "PLS final" = c(paste0(d, pls_dir, "/", GE, "_SNP", n), paste0(d, pls_dir, "/colony2_SNP", n, "_", GE, ".dat")),
               "FL final" = c(paste0(d, "Colony/", GE, "_SNP", n), paste0(d, "Colony/colony2_SNP", n, "_", GE, ".dat")))
  for (o in names(srcs)) {
    a <- read_out(srcs[[o]][1], srcs[[o]][2], o)
    if (is.null(a)) next
    a <- a[a$id %in% known$id, ]
    correct <- sum(a$sire == known$sire[match(a$id, known$id)])
    sim[[length(sim) + 1]] <- data.frame(Rep = r, GE = GE, SNP = n, Output = o, workers = nrow(known),
                                         assigned = nrow(a), correct = correct)
  }
}
sim <- bind_rows(sim) %>%
  mutate(rate = 100 * assigned / workers, accuracy = ifelse(assigned > 0, 100 * correct / assigned, NA))
print(table(sim$Output, sim$SNP))
sim_sum <- sim %>% group_by(GE, SNP, Output) %>%
  summarise(nRep = n(), assigned = mean(assigned), correct = mean(correct),
            rate_mean = mean(rate), rate_sd = sd(rate),
            accuracy_mean = mean(accuracy, na.rm = TRUE), accuracy_sd = sd(accuracy, na.rm = TRUE), .groups = "drop")

#---- Real data ----
real_dir <- "Real_data/"
meta <- read.csv(paste0(real_dir, "Data/SNP_samples_2022.csv"))
raw <- read.table(paste0(real_dir, "Data/Slov_fM_QC.raw"), header = TRUE, check.names = FALSE)
G <- as.matrix(raw[, -(1:6)]); G[is.na(G) | G == 9] <- NA; rownames(G) <- raw$IID
dpcs <- intersect(meta$snp_id[meta$biotype == "dpc"], rownames(G))
wk <- intersect(meta$snp_id[meta$biotype == "worker"], rownames(G))
opp <- sapply(dpcs, function(p) apply(G[wk, , drop = FALSE], 1, function(w) {
  ok <- !is.na(w) & !is.na(G[p, ]); mean(abs(w[ok] - G[p, ok]) == 2) }))
best <- dpcs[apply(opp, 1, which.min)]
clear <- apply(opp, 1, min) <= 0.01 & apply(opp, 1, function(x) sort(x)[2]) >= 3 * apply(opp, 1, min) + 0.01
fl_cfg <- read.table(paste0(real_dir, "Data/Colony/Real_data.BestConfig"), header = TRUE, colClasses = "character")
n_real <- sum(fl_cfg[[1]] %in% wk)   # workers in the Colony analysis
real_srcs <- list("Pairwise paternity" = c("Data/Colony/Real_data", "Data/Colony/colony2.dat"),
                  "PLS final" = c("Data/Colony_PLS/Real_data", "Data/Colony_PLS/colony2.dat"),
                  "FL final" = c("Data/Colony/Real_data", "Data/Colony/colony2.dat"))
real <- bind_rows(lapply(names(real_srcs), function(o) {
  a <- read_out(paste0(real_dir, real_srcs[[o]][1]), paste0(real_dir, real_srcs[[o]][2]), o)
  if (is.null(a)) stop("Missing real-data Colony output: ", o)
  a <- a[a$id %in% wk, ]
  i <- match(a$id, wk)
  data.frame(Output = o, workers = n_real,
             fits = sum(clear[i] & a$sire == best[i]),
             other_dpc_fits = sum(clear[i] & a$sire != best[i]),
             no_dpc_fits = sum(!clear[i]))
}))
print(real)

#---- Table ----
tab <- bind_rows(sim_sum %>% mutate(Data = paste0("Sim_", GE), Array = arrays[as.character(SNP)]) %>%
                   select(Data, Array, Output, nRep, assigned, correct, rate_mean, rate_sd, accuracy_mean, accuracy_sd),
                 real %>% transmute(Data = "Real", Array = "Real chip", Output, nRep = 1, assigned = fits + other_dpc_fits + no_dpc_fits,
                                    correct = NA, rate_mean = 100 * assigned / workers, fits_genotype = fits, no_dpc_fits))
write.csv(tab, "Colony_outputs_comparison.csv", row.names = FALSE)

#---- Plot ----
long <- sim_sum %>%
  transmute(GE = ifelse(GE == "NoGE", "Sim_NoGE", "Sim_WithGE"), Array = factor(arrays[as.character(SNP)], levels = arrays),
            Output = factor(Output, levels = out_levels),
            `Assignment rate` = rate_mean, `Assignment rate_sd` = rate_sd,
            `Assignment accuracy` = accuracy_mean, `Assignment accuracy_sd` = accuracy_sd) %>%
  pivot_longer(c(`Assignment rate`, `Assignment accuracy`), names_to = "Measure", values_to = "value") %>%
  mutate(sd = ifelse(Measure == "Assignment rate", `Assignment rate_sd`, `Assignment accuracy_sd`),
         Measure = factor(Measure, levels = c("Assignment rate", "Assignment accuracy")))
# FL has no 50K result: keep its (empty, zero-height) slot so the bars keep the same three positions, and mark it
long <- bind_rows(long, expand.grid(GE = c("Sim_NoGE", "Sim_WithGE"), Measure = levels(long$Measure), stringsAsFactors = FALSE) %>%
                    mutate(Array = factor("50K", levels = arrays), Output = factor("FL final", levels = out_levels),
                           Measure = factor(Measure, levels = levels(long$Measure)), value = 0, sd = NA_real_) %>%
                    anti_join(long, by = c("GE", "Measure", "Array", "Output")))
na_lab <-expand.grid(GE = c("Sim_NoGE", "Sim_WithGE"), Measure = factor("Assignment rate", levels = levels(long$Measure)),
                      stringsAsFactors = FALSE) %>% mutate(Array = factor("50K", levels = arrays))
dodge <- position_dodge(width = 0.85)
pA <- ggplot(long, aes(Array, value, fill = Output)) +
  geom_col(position = dodge, width = 0.8) +
  geom_errorbar(aes(ymin = pmax(value - sd, 0), ymax = value + sd), position = dodge, width = 0.25, linewidth = 0.4) +
  geom_hline(yintercept = 100, linetype = "dashed", colour = "grey40") +
  # at the FL bar's position (dodge offset 0.85 / 3), written upwards
  geom_text(data = na_lab, aes(x = as.numeric(Array) + 0.85 / 3, y = 4, label = "FL not finished"), inherit.aes = FALSE,
            angle = 90, hjust = 0, size = 3.2, colour = cols[["FL final"]]) +
  facet_grid(Measure ~ GE) +
  scale_fill_manual(values = cols, drop = FALSE) +
  scale_y_continuous(breaks = seq(0, 100, 25)) +
  coord_cartesian(ylim = c(0, 112)) +
  labs(x = "SNP array", y = "%", fill = "Colony output") +
  theme_bw(base_size = 13) + theme(legend.position = "top", panel.grid.minor = element_blank())

real_long <- real %>% select(Output, workers, fits, no_dpc_fits, other_dpc_fits) %>%
  pivot_longer(c(fits, no_dpc_fits, other_dpc_fits), names_to = "Check", values_to = "n") %>%
  filter(n > 0) %>%
  mutate(pct = 100 * n / workers, Output = factor(Output, levels = out_levels),
         Check = factor(recode(Check, fits = "fits the assigned DPC", no_dpc_fits = "no genotyped DPC fits",
                               other_dpc_fits = "another DPC fits"),
                        levels = c("no genotyped DPC fits", "another DPC fits", "fits the assigned DPC")))
real_tot <- real_long %>% group_by(Output) %>% summarise(pct = sum(pct), n = sum(n), .groups = "drop")
pB <- ggplot(real_long, aes(Output, pct, fill = Check)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = n), position = position_stack(vjust = 0.5), size = 3.6, colour = "white") +
  geom_text(data = real_tot, aes(Output, pct, label = paste0(n, " of ", n_real)), inherit.aes = FALSE, vjust = -0.5, size = 3.6) +
  scale_fill_manual(values = c("fits the assigned DPC" = "grey35", "another DPC fits" = "#b2182b", "no genotyped DPC fits" = "#d6604d")) +
  scale_y_continuous(limits = c(0, 75), breaks = seq(0, 75, 25)) +
  labs(x = NULL, y = "% of workers assigned", fill = "Genotype check",
       title = "Real data") +
  theme_bw(base_size = 13) + theme(legend.position = "right", panel.grid.minor = element_blank())

p <- pA / pB + plot_layout(heights = c(2.2, 1)) + plot_annotation(tag_levels = "A")
ggsave("Colony_outputs_comparison.png", p, width = 11, height = 10, dpi = 200, bg = "white")
print("Written Colony_outputs_comparison.png and Colony_outputs_comparison.csv")
