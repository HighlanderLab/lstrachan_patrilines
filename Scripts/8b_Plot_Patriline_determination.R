#######################################################################################################################
# Patriline determination figures: patrilines per queen, split full-sister pairs and merged half-sister pairs
# vs the sister similarity threshold - one figure for the simulated data, one for the real data
#######################################################################################################################
# Added 2026-12-16 after the reviewer found the old patriline figure (Patriline_determination_PatSis.png, written by
# 8_Summarise_patrilines_simData.R, which is unchanged) hard to read. Grouping by sister threshold only (PatSis).
#
# Usage: Rscript Scripts/8b_Plot_Patriline_determination.R <workingDir> [nRep=10]
# Needs: SimRep<r>/Pipeline/7_PatSis_*.Rdata (sim step 7) and Real_data/Pipeline/7_DeterminingPatrilines.Rdata (real step 7).
# Writes to <workingDir>: Patriline_determination_sim_WithGE.png, Patriline_determination_sim_NoGE.png,
#                         Patriline_determination_real.png,
#                         Patriline_determination_sim_perRep.csv, Patriline_determination_summary.csv,
#                         Patriline_determination_real_perQueen.csv
#
# Pairs of workers with the same mother (queen): full sisters (same father) or half-sisters (different fathers).
#   split full-sister pairs (%)   = full-sister pairs NOT placed in the same group / all full-sister pairs   (0 = ideal)
#   merged half-sister pairs (%)  = half-sister pairs placed in the same group / all half-sister pairs      (0 = ideal)
#   patrilines per queen          = estimated sister groups; true = fathers among the sampled workers
# Simulated: phasing without a pedigree (noPed), with genotyping errors (WithGE; NoGE only in the CSVs), 2K and 50K arrays,
#   plus the true haplotypes. Pair counts pooled over the 8 queens of a replicate, patrilines averaged over them; then
#   mean +- SD over the replicates.
# Real: no true fathers. Step 7 keeps only the counts per queen for the real data, so the groups are rebuilt here with the
#   step-7 functions and inputs (checked against the stored counts). Patrilines per queen: each queen and the mean over the
#   queens. Merged half-sister pairs: only pairs known to be half-sisters, i.e. assigned to different AlphaAssign sires
#   (Route 1: all its workers have a sire; Route 2: pairs in which both workers have one). Half-sisters whose fathers came
#   from the same DPC cannot be identified, so this misses the merges of related patrilines (computed for the simulated data
#   too, columns *_diffsire in the CSVs, to show the difference).
#######################################################################################################################

args <- commandArgs(trailingOnly = TRUE)
workingDir <- args[1]
nRep <- if (length(args) >= 2) as.integer(args[2]) else 10
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2) })
source(file.path(workingDir, "Scripts/7_DeterminingPatrilines_functions.R"))   # haplotype_similarity_matrix, single_linkage_groups
setwd(workingDir)

thresholds <- c(1, 0.95, 0.9, 0.85, 0.75)   # as in step 7 (list names sis1, sis0.95, ...)

# Pair counts of one queen. group = estimated sister group per worker; father = true father (sim) or NULL (real);
# sire = assigned sire (DPC) per worker or NA.
pair_counts <- function(group, father = NULL, sire = NULL) {
  n <- length(group)
  out <- c(n = n, n_groups = length(unique(group)), pairs = 0, grouped = 0, n_fathers = NA, full = NA, grouped_full = NA,
           diffsire = NA, grouped_diffsire = NA)
  if (!is.null(father)) out[["n_fathers"]] <- length(unique(father))
  if (n >= 2) {
    i <- combn(n, 2)
    same_grp <- group[i[1, ]] == group[i[2, ]]
    out[["pairs"]] <- ncol(i); out[["grouped"]] <- sum(same_grp)
    if (!is.null(father)) {
      same_f <- father[i[1, ]] == father[i[2, ]]
      out[["full"]] <- sum(same_f); out[["grouped_full"]] <- sum(same_grp & same_f)
    }
    if (!is.null(sire)) {
      diff_s <- !is.na(sire[i[1, ]]) & !is.na(sire[i[2, ]]) & sire[i[1, ]] != sire[i[2, ]]
      out[["diffsire"]] <- sum(diff_s); out[["grouped_diffsire"]] <- sum(same_grp & diff_s)
    }
  } else if (!is.null(father)) out[c("full", "grouped_full")] <- 0
  out
}
pct <- function(a, b) if (is.na(b) || b == 0) NA_real_ else 100 * a / b
pooled_measures <- function(m) {   # m = matrix of pair_counts rows (one per queen)
  s <- colSums(m, na.rm = TRUE)
  has_truth <- !all(is.na(m[, "full"]))
  half <- s[["pairs"]] - s[["full"]]; grouped_half <- s[["grouped"]] - s[["grouped_full"]]
  data.frame(split_full = if (has_truth) pct(s[["full"]] - s[["grouped_full"]], s[["full"]]) else NA,
             merged_half = if (has_truth) pct(grouped_half, half) else NA,
             merged_half_diffsire = if (all(is.na(m[, "diffsire"]))) NA else pct(s[["grouped_diffsire"]], s[["diffsire"]]),
             purity = if (has_truth) pct(s[["grouped_full"]], s[["grouped"]]) else NA,   # for reference, not plotted
             est_per_queen = mean(m[, "n_groups"]), true_per_queen = mean(m[, "n_fathers"]),
             workers_per_queen = mean(m[, "n"]))
}

#################### Simulated ####################
runs <- rbind(
  expand.grid(GE = c("NoGE", "WithGE"), Array = c("2k", "50k"), Route = c("Route1", "Route2"), stringsAsFactors = FALSE),
  data.frame(GE = "True", Array = "True", Route = c("Route1", "Route2")))
runs$file <- ifelse(runs$GE == "True", paste0("7_PatSis_SimTrue_", runs$Route, ".Rdata"),
                    paste0("7_PatSis_", runs$GE, "_SNP", runs$Array, "_", runs$Route, "_noPed.Rdata"))
load_step7 <- function(r, file) {
  f <- file.path(workingDir, paste0("SimRep", r), "Pipeline", file)
  if (!file.exists(f)) stop("Missing ", f)
  e <- new.env(); load(f, envir = e); e$result
}

sim <- list()
for (r in seq_len(nRep)) for (k in seq_len(nrow(runs))) {
  result <- load_step7(r, runs$file[k])
  # Assigned sires (for the *_diffsire columns): Route 1 stores them; Route 2 takes them from Route 1 of the same data set
  sire_src <- if (runs$Route[k] == "Route2" && runs$GE[k] != "True")
    load_step7(r, sub("_Route2_", "_Route1_", runs$file[k])) else NULL
  for (th in names(result)) {
    wa <- result[[th]]$worker_assignments
    if (!is.data.frame(wa)) { warning("SimRep", r, " ", runs$file[k], " ", th, ": no worker table"); next }
    sire <- if (runs$GE[k] == "True") rep(NA, nrow(wa)) else if (is.null(sire_src)) wa$recon_dpq else {
      s1 <- sire_src[[th]]$worker_assignments; s1$recon_dpq[match(wa$worker_id, s1$worker_id)] }
    m <- do.call(rbind, lapply(split(seq_len(nrow(wa)), wa$queen_id), function(ix)
      pair_counts(wa$sister_group[ix], wa$actual_father[ix], sire[ix])))
    sim[[length(sim) + 1]] <- data.frame(Rep = r, runs[k, c("GE", "Array", "Route")],
                                         threshold = as.numeric(sub("sis", "", th)), pooled_measures(m))
  }
}
sim <- do.call(rbind, sim)
write.csv(sim, "Patriline_determination_sim_perRep.csv", row.names = FALSE, quote = FALSE)
# The same sampled workers in every data set of a replicate -> one true number of patrilines per replicate
stopifnot(all(tapply(sim$true_per_queen, sim$Rep, function(v) diff(range(v))) < 1e-9))

sim_summ <- sim %>% group_by(GE, Array, Route, threshold) %>%
  summarise(nRep = n(), across(c(split_full, merged_half, merged_half_diffsire, purity, est_per_queen, true_per_queen,
                                 workers_per_queen),
                               list(mean = ~mean(.x, na.rm = TRUE), sd = ~sd(.x, na.rm = TRUE))), .groups = "drop") %>%
  mutate(across(where(is.numeric), ~ifelse(is.nan(.x), NA, .x)))

#################### Real ####################
re <- new.env()
load("Real_data/Pipeline/7_DeterminingPatrilines.Rdata", envir = re)
real_ped <- re$Slov_pedigree_mat_filtered            # id, dpc, mother (all 237 workers)
names(real_ped) <- c("id", "dpc", "mother")
real_sire <- setNames(re$Slov_pedigree_rec_filter$sire, re$Slov_pedigree_rec_filter$id)   # AlphaAssign sires (118 workers)
real_routes <- list(Route1 = list(hap = re$Route1_Real$results_flipped, stored = re$PatSis_Real_Route1),
                    Route2 = list(hap = re$Route2_Real$phased_results_flipped, stored = re$PatSis_Real_Route2))

# Rebuild the step-7 sister groups (same steps as SisterONLY_calc_nPaternity_Accuracy)
real_groups <- function(hap, th) {
  rp <- hap[grep("_paternal$", rownames(hap)), , drop = FALSE]
  do.call(rbind, lapply(unique(real_ped$mother), function(q) {
    ids <- real_ped$id[real_ped$mother == q]
    sp <- rp[grep(paste0("^(", paste(ids, collapse = "|"), ")_paternal$"), rownames(rp)), , drop = FALSE]
    if (nrow(sp) == 0) return(NULL)
    g <- single_linkage_groups(haplotype_similarity_matrix(sp), th)
    data.frame(queen = q, worker = sub("_paternal$", "", unlist(g)), group = rep(seq_along(g), lengths(g)))
  }))
}
real <- list(); real_queen <- list()
for (route in names(real_routes)) for (th in thresholds) {
  g <- real_groups(real_routes[[route]]$hap, th)
  stored <- real_routes[[route]]$stored[[paste0("sis", th)]]$nPaternity
  q <- factor(g$queen, levels = stored$queen_id)
  rebuilt_n <- tapply(g$group, q, function(v) length(unique(v))); rebuilt_n[is.na(rebuilt_n)] <- 0
  if (!all(rebuilt_n == stored$num_sister_groups_estimated) || !all(table(q) == stored$num_workers_clustered))
    stop("Real ", route, " threshold ", th, ": rebuilt groups do not match the stored step-7 counts")
  m <- do.call(rbind, lapply(split(seq_len(nrow(g)), g$queen), function(ix)
    pair_counts(g$group[ix], NULL, unname(real_sire[g$worker[ix]]))))
  pm <- pooled_measures(m)
  real[[length(real) + 1]] <- data.frame(Route = route, threshold = th, est_per_queen = pm$est_per_queen,
                                         est_per_queen_sd = sd(m[, "n_groups"]),
                                         merged_half_diffsire = pm$merged_half_diffsire,
                                         diffsire_pairs = sum(m[, "diffsire"]), grouped_diffsire = sum(m[, "grouped_diffsire"]),
                                         workers_per_queen = pm$workers_per_queen, queens = nrow(m))
  real_queen[[length(real_queen) + 1]] <- data.frame(Route = route, threshold = th, queen = rownames(m),
                                                     workers = m[, "n"], patrilines = m[, "n_groups"])
}
real <- do.call(rbind, real); real_queen <- do.call(rbind, real_queen)
cat("Real: rebuilt sister groups match the stored step-7 counts for every route and threshold\n")
write.csv(real_queen, "Patriline_determination_real_perQueen.csv", row.names = FALSE, quote = FALSE)
write.csv(bind_rows(sim_summ %>% mutate(Data = "Sim"), real %>% mutate(Data = "Real", GE = "Real", Array = "Real")),
          "Patriline_determination_summary.csv", row.names = FALSE, quote = FALSE)
print(as.data.frame(sim_summ %>% filter(GE == "WithGE") %>%
  select(Route, Array, threshold, est_per_queen_mean, split_full_mean, merged_half_mean, merged_half_diffsire_mean)), digits = 3)
print(real, digits = 3)
cat("WithGE - NoGE, largest absolute difference: split",
    round(max(abs(sim_summ$split_full_mean[sim_summ$GE == "WithGE"] - sim_summ$split_full_mean[sim_summ$GE == "NoGE"]), na.rm = TRUE), 2),
    "points; merged", round(max(abs(sim_summ$merged_half_mean[sim_summ$GE == "WithGE"] - sim_summ$merged_half_mean[sim_summ$GE == "NoGE"]), na.rm = TRUE), 2),
    "points; patrilines per queen",
    round(max(abs(sim_summ$est_per_queen_mean[sim_summ$GE == "WithGE"] - sim_summ$est_per_queen_mean[sim_summ$GE == "NoGE"])), 2), "\n")

#################### Shared plot settings ####################
route_lab <- c(Route1 = "Route_recPed", Route2 = "Route_matPed")
pd <- position_dodge(width = 0.012)
base_theme <- theme_bw(base_size = 13) +
  theme(legend.position = "top", strip.placement = "outside", strip.background.y = element_blank(),
        strip.text.y.left = element_text(angle = 90, size = 12), panel.grid.minor = element_blank(),
        legend.key.width = unit(1.6, "lines"), plot.caption = element_text(hjust = 0, colour = "grey30", size = 9.2))
x_scale <- scale_x_continuous("Sister similarity threshold", breaks = thresholds)
y_scale <- scale_y_continuous(NULL, breaks = function(l) if (max(l) > 50) seq(0, 100, 25) else seq(0, 30, 10))

#################### Figure 1: simulated ####################
meas_lab <- c(est_per_queen = "Patrilines per colony", split_full = "Split full-sister pairs (%)",
              merged_half = "Merged half-sister pairs (%)")
data_lab <- c(True = "True haplotypes", `2k` = "2K array", `50k` = "50K array")
# Plot data for one genotyping-error setting ("WithGE" or "NoGE") plus the true haplotypes (which have no errors)
sim_plot_data <- function(ge) sim_summ %>% filter(GE %in% c(ge, "True")) %>%
  pivot_longer(paste0(names(meas_lab), "_mean"), names_to = "Measure", values_to = "Mean") %>%
  mutate(Measure = sub("_mean$", "", Measure),
         SD = case_when(Measure == "split_full" ~ split_full_sd, Measure == "merged_half" ~ merged_half_sd,
                        TRUE ~ est_per_queen_sd),
         ymin = pmax(Mean - SD, 0), ymax = ifelse(Measure == "est_per_queen", Mean + SD, pmin(Mean + SD, 100)),
         Measure = factor(meas_lab[Measure], levels = meas_lab),
         Route = factor(route_lab[Route], levels = route_lab),
         Data = factor(data_lab[Array], levels = data_lab))
plot_dat <- sim_plot_data("WithGE")
true_band <- sim_summ %>% filter(GE == "WithGE", Array == "2k", threshold == 1) %>%
  transmute(Route = factor(route_lab[Route], levels = route_lab), Measure = factor(meas_lab[["est_per_queen"]], levels = meas_lab),
            m = true_per_queen_mean, lo = true_per_queen_mean - true_per_queen_sd, hi = true_per_queen_mean + true_per_queen_sd,
            lab = sprintf("true: %.1f", true_per_queen_mean))
ref0 <- data.frame(Measure = factor(meas_lab[c("split_full", "merged_half")], levels = meas_lab), y = 0)
y_range <- data.frame(Measure = factor(meas_lab[rep(names(meas_lab), 2)], levels = meas_lab),
                      threshold = 0.85, Mean = c(30, 100, 100, 0, 0, 0))   # 0-30 patrilines (30 workers per queen), 0-100 %
cols   <- setNames(c("#3d3d3d", "#257de0", "#f47230"), data_lab)
shapes <- setNames(c(15, 16, 17), data_lab)

p_sim_withGE <- ggplot(plot_dat, aes(threshold, Mean, colour = Data, shape = Data, group = Data)) +
  geom_blank(data = y_range, aes(threshold, Mean), inherit.aes = FALSE) +
  geom_rect(data = true_band, aes(xmin = -Inf, xmax = Inf, ymin = lo, ymax = hi), inherit.aes = FALSE, fill = "grey88") +
  geom_hline(data = true_band, aes(yintercept = m), colour = "grey45", linewidth = 0.6) +
  geom_text(data = true_band, aes(x = 0.755, y = hi, label = lab), inherit.aes = FALSE, hjust = 0, vjust = -0.4,
            size = 3.5, colour = "grey30") +
  geom_hline(data = ref0, aes(yintercept = y), colour = "grey60", linetype = "dashed", linewidth = 0.4) +
  geom_errorbar(aes(ymin = ymin, ymax = ymax), width = 0, linewidth = 0.5, position = pd, na.rm = TRUE) +
  geom_line(linewidth = 0.8, position = pd, na.rm = TRUE) +
  geom_point(size = 2.6, position = pd, na.rm = TRUE) +
  facet_grid(rows = vars(Measure), cols = vars(Route), switch = "y", scales = "free_y") +
  scale_colour_manual(NULL, values = cols) + scale_shape_manual(NULL, values = shapes) +
  x_scale + y_scale +
  theme_bw(base_size=16)
ggsave("Patriline_determination_sim_WithGE.png", p_sim_withGE, width = 9.5, height = 9, dpi = 200)

# Same figure without genotyping errors (2026-12-16, user): p_sim with its main data replaced; all layers with their own
# data (true number of patrilines, reference lines, y ranges), the scales and the theme stay the same. The true number of
# patrilines is the same in both (same sampled workers).
p_sim_noGE <- p_sim + sim_plot_data("NoGE")
ggsave("Patriline_determination_sim_NoGE.png", p_sim_noGE, width = 9.5, height = 9, dpi = 200)

#################### Figure 2: real ####################
meas_lab_r <- c(est_per_queen = "Patrilines per colony", merged_half_diffsire = "Merged half-sister pairs (%)")
real_mean <- real %>% pivot_longer(c(est_per_queen, merged_half_diffsire), names_to = "Measure", values_to = "Mean") %>%
  mutate(Measure = factor(meas_lab_r[Measure], levels = meas_lab_r), Route = factor(route_lab[Route], levels = route_lab))
real_q <- real_queen %>% mutate(Measure = factor(meas_lab_r[["est_per_queen"]], levels = meas_lab_r),
                                Route = factor(route_lab[Route], levels = route_lab))
y_range_r <- data.frame(Measure = factor(meas_lab_r[rep(names(meas_lab_r), 2)], levels = meas_lab_r),
                        threshold = 0.85, Mean = c(30, 100, 0, 0))
ref0_r <- data.frame(Measure = factor(meas_lab_r[["merged_half_diffsire"]], levels = meas_lab_r), y = 0)
real_col <- "#257de0"

p_real <- ggplot(real_mean, aes(threshold, Mean)) +
  geom_blank(data = y_range_r, aes(threshold, Mean)) +
  geom_hline(data = ref0_r, aes(yintercept = y), colour = "grey60", linetype = "dashed", linewidth = 0.4) +
  geom_line(data = real_q, aes(threshold, patrilines, group = queen), colour = "grey70", linewidth = 0.4) +
  geom_line(colour = real_col, linewidth = 0.9, na.rm = TRUE) +
  geom_point(colour = real_col, size = 2.6, na.rm = TRUE) +
  facet_grid(rows = vars(Measure), cols = vars(Route), switch = "y", scales = "free_y") +
  x_scale + y_scale +
  base_theme
ggsave("Patriline_determination_real.png", p_real, width = 9.5, height = 6.6, dpi = 200)
cat("Written: Patriline_determination_sim_WithGE.png, Patriline_determination_sim_NoGE.png, Patriline_determination_real.png and the CSVs\n")



  labs(caption = paste(
    "Real data, 8 queens, phased without a pedigree. Route 1: only workers with an assigned sire (about 15 per queen); Route 2: all",
    "workers (about 30 per queen). Patrilines per queen: grey = each queen, blue = mean over the queens.",
    "Merged half-sister pairs: only pairs known to be half-sisters, i.e. assigned to different sires (Route 2: pairs in which both",
    "workers have a sire), placed in the same group. Half-sisters whose fathers came from the same drone-producing colony cannot be",
    "identified; in the simulated data all merges at 0.85 were of this kind (CSV: merged_half vs merged_half_diffsire).",
    sep = "\n")) +
