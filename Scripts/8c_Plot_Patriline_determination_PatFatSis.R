#######################################################################################################################
# Worker-drone patriline determination (PatFatSis) figure: patrilines per colony and workers assigned to their true
# father vs the sister similarity threshold, one column per father similarity threshold
#######################################################################################################################
# Added 2026-12-17. Companion of 8b_Plot_Patriline_determination.R (worker-worker, PatSis) in the same style.
# Simulated data only: the real data have no true fathers.
#
# Usage: Rscript Scripts/8c_Plot_Patriline_determination_PatFatSis.R <workingDir>
# Needs (in <workingDir>): PatFatSis_summary.csv (8_Summarise_patrilines_simData.R; one row per replicate x data set x
#   route x threshold pair) and Patriline_determination_sim_perRep.csv (8b; true number of patrilines per colony).
# Writes: Patriline_determination_PatFatSis_WithGE.png, Patriline_determination_PatFatSis_NoGE.png
#
# Phasing without a pedigree (noPed), 2K and 50K arrays, plus the true haplotypes (no errors). Mean +- SD over replicates.
#   patrilines per colony               = avg_n_patrilines (patrilines after the father step; groups whose father was not
#                                         found stay as sister groups)
#   workers assigned to true father (%) = avg_correct_patrilines
# The true number of patrilines comes from 8b, not from avg_correct_n_patrilines, because the latter is a mean of the
# per-colony ratios estimated/true and cannot be turned back into a count.
#######################################################################################################################

args <- commandArgs(trailingOnly = TRUE)
workingDir <- if (length(args) >= 1) args[1] else "."
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2) })
setwd(workingDir)

d <- read.csv("PatFatSis_summary.csv") %>%
  filter(Pedigree %in% c("noPed", "True")) %>%
  mutate(GE = ifelse(data_type == "True", "True", sub("_.*", "", data_type)),
         Array = ifelse(data_type == "True", "True", sub(".*_", "", data_type)))

summ <- d %>% group_by(GE, Array, Route, father_thresholds, sister_thresholds) %>%
  summarise(nRep = n(),
            across(c(avg_n_patrilines, avg_correct_patrilines),
                   list(mean = ~mean(.x, na.rm = TRUE), sd = ~sd(.x, na.rm = TRUE))), .groups = "drop")
stopifnot(all(summ$nRep == max(summ$nRep)))

# True number of patrilines per colony: one value per replicate (same sampled workers in every data set)
true_rep <- read.csv("Patriline_determination_sim_perRep.csv") %>% group_by(Rep) %>%
  summarise(true = first(true_per_queen), .groups = "drop")
true_m <- mean(true_rep$true); true_sd <- sd(true_rep$true)

#################### Plot ####################
route_lab <- c(Route1 = "Route_recPed", Route2 = "Route_matPed")
meas_lab  <- c(avg_n_patrilines = "Patrilines per colony", avg_correct_patrilines = "Workers assigned to\ntrue father (%)")
data_lab  <- c(True = "True haplotypes", `2k` = "2K array", `50k` = "50K array")
fath_lab  <- function(x) paste("Father threshold", formatC(x, format = "f", digits = 2))
fath_lev  <- fath_lab(sort(unique(summ$father_thresholds)))
thresholds <- sort(unique(summ$sister_thresholds))

plot_data <- function(ge) summ %>% filter(GE %in% c(ge, "True")) %>%
  pivot_longer(paste0(names(meas_lab), "_mean"), names_to = "Measure", values_to = "Mean") %>%
  mutate(Measure = sub("_mean$", "", Measure),
         SD = ifelse(Measure == "avg_n_patrilines", avg_n_patrilines_sd, avg_correct_patrilines_sd),
         ymin = pmax(Mean - SD, 0), ymax = ifelse(Measure == "avg_n_patrilines", Mean + SD, pmin(Mean + SD, 100)),
         Measure = factor(meas_lab[Measure], levels = meas_lab),
         Route = factor(route_lab[Route], levels = route_lab),
         Data = factor(data_lab[Array], levels = data_lab),
         Father = factor(fath_lab(father_thresholds), levels = fath_lev),
         grp = interaction(Data, Route))

true_band <- data.frame(Measure = factor(meas_lab[["avg_n_patrilines"]], levels = meas_lab),
                        Father = factor(fath_lev, levels = fath_lev),
                        m = true_m, lo = true_m - true_sd, hi = true_m + true_sd, lab = sprintf("true: %.1f", true_m))
ref100 <- data.frame(Measure = factor(meas_lab[["avg_correct_patrilines"]], levels = meas_lab), y = 100)
y_range <- data.frame(Measure = factor(meas_lab[rep(names(meas_lab), 2)], levels = meas_lab),
                      sister_thresholds = 0.85, Mean = c(30, 100, 0, 0))   # 0-30 patrilines (30 workers per colony), 0-100 %
cols   <- setNames(c("#3d3d3d", "#257de0", "#f47230"), data_lab)
shapes <- setNames(c(15, 16, 17), data_lab)
pd <- position_dodge(width = 0.02)

make_plot <- function(ge) ggplot(plot_data(ge), aes(sister_thresholds, Mean, colour = Data, shape = Data,
                                                     linetype = Route, group = grp)) +
  geom_blank(data = y_range, aes(sister_thresholds, Mean), inherit.aes = FALSE) +
  geom_rect(data = true_band, aes(xmin = -Inf, xmax = Inf, ymin = lo, ymax = hi), inherit.aes = FALSE, fill = "grey88") +
  geom_hline(data = true_band, aes(yintercept = m), colour = "grey45", linewidth = 0.6) +
  geom_text(data = true_band, aes(x = 0.755, y = hi, label = lab), inherit.aes = FALSE, hjust = 0, vjust = -0.4,
            size = 3.5, colour = "grey30") +
  geom_hline(data = ref100, aes(yintercept = y), colour = "grey60", linetype = "dashed", linewidth = 0.4) +
  geom_errorbar(aes(ymin = ymin, ymax = ymax), width = 0, linewidth = 0.5, linetype = "solid", position = pd, na.rm = TRUE) +
  geom_line(linewidth = 0.8, position = pd, na.rm = TRUE) +
  geom_point(size = 2.6, position = pd, na.rm = TRUE) +
  facet_grid(rows = vars(Measure), cols = vars(Father), switch = "y", scales = "free_y") +
  scale_colour_manual(NULL, values = cols) + scale_shape_manual(NULL, values = shapes) +
  scale_linetype_manual(NULL, values = c(Route_recPed = "solid", Route_matPed = "22")) +
  scale_x_continuous("Sister similarity threshold", breaks = thresholds) +
  scale_y_continuous(NULL, breaks = function(l) if (max(l) > 50) seq(0, 100, 25) else seq(0, 30, 10)) +
  guides(linetype = guide_legend(override.aes = list(colour = "grey30", shape = NA))) +
  theme_bw(base_size = 16) +
  theme(strip.placement = "outside", strip.background.y = element_blank(), panel.grid.minor = element_blank(),
        legend.key.width = unit(2, "lines"), axis.text.x = element_text(size = 11))

for (ge in c("WithGE", "NoGE")) {
  f <- paste0("Patriline_determination_PatFatSis_", ge, ".png")
  ggsave(f, make_plot(ge), width = 13, height = 6.8, dpi = 200)
  cat("Written:", f, "\n")
}
print(as.data.frame(summ %>% filter(GE %in% c("WithGE", "True")) %>%
  select(Array, Route, father_thresholds, sister_thresholds, avg_n_patrilines_mean, avg_correct_patrilines_mean)), digits = 3)
