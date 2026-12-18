#######################################################################################################################
#************************************* Summarising Patriline determination *******************************
#######################################################################################################################
#Creating workable tables to view and summarise results of the patriline determination 

args = commandArgs(trailingOnly=TRUE)
Rep = args[1]
workingDir = args[2]
softwareDir = args[3]

library(ggplot2)
library(gridExtra)
library(cowplot) 
library(dplyr)
library(tidyr)

source(paste0(workingDir, "/Scripts/6_Checking_Gametic_MendelianSampling_Values_functions.R"))

# Set working directory
setwd(workingDir)


###########################################################################
# First summarise the MS results
###########################################################################

Route1_Mendelian_sim_df_all <- data.frame()
Route2_Mendelian_sim_df_all <- data.frame()

nRep = 10
for (rep in 1:nRep) {
  print(rep)
  load(paste0(workingDir, "/SimRep", rep, "/Outputs/MendelianSampling/Route1_Mend_Sim.Rdata"))
  load(paste0(workingDir, "/SimRep", rep, "/Outputs/MendelianSampling/Route2_Mend_Sim.Rdata"))
  Route1_Mendelian_sim_df$Rep <- rep
  Route1_Mendelian_sim_df_all <- rbind(Route1_Mendelian_sim_df_all, rbind(Route1_Mendelian_sim_df))
  Route2_Mendelian_sim_df$Rep <- rep
  if (!"Pedigree" %in% names(Route1_Mendelian_sim_df) || !"Pedigree" %in% names(Route2_Mendelian_sim_df)) {
    stop("SimRep", rep, ": step-6 results have no Pedigree column - rerun step 6")
  }
  Route2_Mendelian_sim_df_all <- rbind(Route2_Mendelian_sim_df_all, rbind(Route2_Mendelian_sim_df))
}


######### Route 1 ##################
# Convert to long format
df_long_R1 <- Route1_Mendelian_sim_df_all %>%
  pivot_longer(
    cols = c(Maternal_Mendelian, Dpc_Mendelian),
    names_to = "Path",
    values_to = "MS"
  )

# MS = signed Mendelian sampling deviation (mean of haplotype allele - parent average; step 6 stores the signed
# mean again since 2026-12-15, before that the mean absolute deviation). One x grid for all densities, covering
# the simulated Route 1 and Route 2 values and the real values (before: Route 1 sim only, so other values
# outside its range were cut off).
real_ms_env <- new.env()
load(paste0(workingDir, "/Real_data/Outputs/MendelianSampling/Route1_Mend.Rdata"), envir = real_ms_env)
load(paste0(workingDir, "/Real_data/Outputs/MendelianSampling/Route2_Mend.Rdata"), envir = real_ms_env)
all_ms <- c(df_long_R1$MS, Route2_Mendelian_sim_df_all$Maternal_Mendelian,
            real_ms_env$Route1_Gametic_Slov$Maternal_Mendelian, real_ms_env$Route1_Gametic_Slov$Dpc_Mendelian,
            real_ms_env$Route2_Gametic_Slov$Maternal_Mendelian)
grid <- seq(
  min(all_ms, na.rm = TRUE),
  max(all_ms, na.rm = TRUE),
  length.out = 1024
)


# Compute density per replicate per variable
densities_R1 <- df_long_R1 %>%
  group_by(Pedigree, Phasing, Path, Rep) %>%
  do({

    d <- density(.$MS, from = min(grid), to = max(grid), n = length(grid))

    tibble(
      x = grid,   # <-- FORCE SAME X FOR ALL REPLICATES
      y = approx(d$x, d$y, xout = grid)$y
    )

  }) %>%
  ungroup()

# Summarize densities across replicates
summary_density_R1 <- densities_R1 %>%
  group_by(Pedigree, Phasing, Path, x) %>%
  summarise(
    mean_y = mean(y),
    sd = sd(y),
    sem = sd(y) / sqrt(n()),
    .groups = "drop"
  )

mean_lines_R1 <- df_long_R1 %>%
  group_by(Pedigree, Phasing, Path) %>%
  summarise(
    mean_value = mean(MS, na.rm = TRUE),
    sd_value = sd(MS, na.rm = TRUE),
    .groups = "drop"
  )


################### Route 2 #################3
# Convert to long format
df_long_R2 <- Route2_Mendelian_sim_df_all %>%
  pivot_longer(
    cols = c(Maternal_Mendelian),
    names_to = "Path",
    values_to = "MS"
  )

# Compute density per replicate per variable
densities_R2 <- df_long_R2 %>%
  group_by(Pedigree, Phasing, Path, Rep) %>%
  do({

    d <- density(.$MS, from = min(grid), to = max(grid), n = length(grid))

    tibble(
      x = grid,   # <-- FORCE SAME X FOR ALL REPLICATES
      y = approx(d$x, d$y, xout = grid)$y
    )

  }) %>%
  ungroup()

# Summarize densities across replicates
summary_density_R2 <- densities_R2 %>%
  group_by(Pedigree, Phasing, Path, x) %>%
  summarise(
    mean_y = mean(y),
    sd = sd(y),
    sem = sd(y) / sqrt(n()),
    .groups = "drop"
  )

mean_lines_R2 <- df_long_R2 %>%
  group_by(Pedigree, Phasing, Path) %>%
  summarise(
    mean_value = mean(MS, na.rm = TRUE),
    sd_value = sd(MS, na.rm = TRUE),
    .groups = "drop"
  )

############### Real data ####################
load(paste0(workingDir, "/Real_data/Outputs/MendelianSampling/Route1_Mend.Rdata")) #loads Route1_Gametic_Slov
load(paste0(workingDir, "/Real_data/Outputs/MendelianSampling/Route2_Mend.Rdata")) #loads Route2_Gametic_Slov

Route1_Gametic_Slov$Rep <- 1
Route1_Gametic_Slov$Pedigree <- "noPed"  # real data phased without a pedigree since 2026-12-10 (both routes; before: recPed)
df_long_R1_real <- Route1_Gametic_Slov %>%
  pivot_longer(
    cols = c(Maternal_Mendelian, Dpc_Mendelian),
    names_to = "Path",
    values_to = "MS"
  )

densities_R1_real <- df_long_R1_real %>%
  group_by(Pedigree, Phasing, Path, Rep) %>%
  do({
    d <- density(.$MS, from = min(grid), to = max(grid), n = length(grid))
    tibble(
      x = grid,   # <-- FORCE SAME X FOR ALL REPLICATES
      y = approx(d$x, d$y, xout = grid)$y
    )
  }) %>% ungroup()

# Summarize densities  - just to match sim datas
summary_density_R1_real <- densities_R1_real %>%
  group_by(Pedigree, Phasing, Path, x) %>%
  summarise(
    mean_y = mean(y),
    sd = sd(y),
    sem = sd(y) / sqrt(n()),
    .groups = "drop"
  )

mean_lines_R1_real <- df_long_R1_real %>%
  group_by(Pedigree, Phasing, Path) %>%
  summarise(
    mean_value = mean(MS, na.rm = TRUE),
    sd_value = sd(MS, na.rm = TRUE),
    .groups = "drop"
  )

###### Route 2
Route2_Gametic_Slov$Rep <- 1
Route2_Gametic_Slov$Pedigree <- "noPed"  # real data phased without a pedigree since 2026-12-10 (before: matPed)
df_long_R2_real <- Route2_Gametic_Slov %>%
  pivot_longer(
    cols = c(Maternal_Mendelian),
    names_to = "Path",
    values_to = "MS"
  )

densities_R2_real <- df_long_R2_real %>%
  group_by(Pedigree, Phasing, Path, Rep) %>%
  do({
    d <- density(.$MS, from = min(grid), to = max(grid), n = length(grid))
    tibble(
      x = grid,   # <-- FORCE SAME X FOR ALL REPLICATES
      y = approx(d$x, d$y, xout = grid)$y
    )
  }) %>%  ungroup()

# Summarize to match sim data
summary_density_R2_real <- densities_R2_real %>%
  group_by(Pedigree, Phasing, Path, x) %>%
  summarise(
    mean_y = mean(y),
    sd = sd(y),
    sem = sd(y) / sqrt(n()),
    .groups = "drop"
  )

mean_lines_R2_real <- df_long_R2_real %>%
  group_by(Pedigree, Phasing, Path) %>%
  summarise(
    mean_value = mean(MS, na.rm = TRUE),
    sd_value = sd(MS, na.rm = TRUE),
    .groups = "drop"
  )



####################### Combine for plotting ########################
# Plot rows: route + phasing pedigree. True (sim) goes with each route's original phasing
# (Route 1 = recPed, Route 2 = matPed). Real data is phased without a pedigree since 2026-12-10, so it sits in
# Route1_noPed and Route2_noPed; sim Route 2 noPed is in step 6 since 2026-12-11 (Pedigree = "noPed").
# Phasing pedigrees shown in MS_plot.png and MS_excess_plot.png (2026-12-16, user: noPed only). The CSV summaries
# keep all of them; set plot_pedigrees <- c("recPed", "matPed", "noPed") for the full comparison. The true
# haplotypes (Sim_True) are drawn in each route's original row (Route 1 recPed, Route 2 matPed) if it is shown,
# otherwise in the first shown row of that route.
plot_pedigrees <- "noPed"
route_levels_all <- c("Route1_recPed", "Route1_matPed", "Route1_noPed", "Route2_matPed", "Route2_noPed")
route_levels <- route_levels_all[sub("^Route[12]_", "", route_levels_all) %in% plot_pedigrees]
ms_route_label <- function(route, Pedigree) {
  true_ped <- ifelse(route == "Route1", "recPed", "matPed")
  true_ped <- ifelse(true_ped %in% plot_pedigrees, true_ped, plot_pedigrees[1])
  ped <- ifelse(Pedigree == "True", true_ped, Pedigree)
  factor(paste0(route, "_", ped), levels = route_levels)   # NA = not plotted
}
# Same with all rows and True in its original row, for the CSV summaries
ms_route_label_all <- function(route, Pedigree) {
  ped <- ifelse(Pedigree == "True", ifelse(route == "Route1", "recPed", "matPed"), Pedigree)
  factor(paste0(route, "_", ped), levels = route_levels_all)
}
densities_R1$Route <- ms_route_label("Route1", densities_R1$Pedigree)
densities_R2$Route <- ms_route_label("Route2", densities_R2$Pedigree)
densities_R1_real$Route <- ms_route_label("Route1", densities_R1_real$Pedigree)
densities_R2_real$Route <- ms_route_label("Route2", densities_R2_real$Pedigree)
densities <- do.call(rbind, list(densities_R1, densities_R2, densities_R1_real, densities_R2_real))
densities$Phasing <- gsub("Phased_", "", densities$Phasing)
table(densities$Phasing)
densities$Phasing <- factor(densities$Phasing,
                             levels = c("True", "NoGE_2k", "WithGE_2k", "NoGE_50k", "WithGE_50k", "Real"))


summary_density_R1$Route <- ms_route_label("Route1", summary_density_R1$Pedigree)
summary_density_R2$Route <- ms_route_label("Route2", summary_density_R2$Pedigree)
summary_density_R1_real$Route <- ms_route_label("Route1", summary_density_R1_real$Pedigree)
summary_density_R2_real$Route <- ms_route_label("Route2", summary_density_R2_real$Pedigree)
summary_density <- do.call(rbind, list(summary_density_R1, summary_density_R2, summary_density_R1_real, summary_density_R2_real))
summary_density$Phasing <- gsub("Phased_", "", summary_density$Phasing)
table(summary_density$Phasing)
summary_density$Phasing <- factor(summary_density$Phasing,
                             levels = c("True", "NoGE_2k", "WithGE_2k", "NoGE_50k", "WithGE_50k", "Real"))

mean_lines_R1$Route <- ms_route_label("Route1", mean_lines_R1$Pedigree)
mean_lines_R2$Route <- ms_route_label("Route2", mean_lines_R2$Pedigree)
mean_lines_R1_real$Route <- ms_route_label("Route1", mean_lines_R1_real$Pedigree)
mean_lines_R2_real$Route <- ms_route_label("Route2", mean_lines_R2_real$Pedigree)
mean_lines <- do.call(rbind, list(mean_lines_R1, mean_lines_R2, mean_lines_R1_real, mean_lines_R2_real))
mean_lines$Phasing <- gsub("Phased_", "", mean_lines$Phasing)  
mean_lines$Phasing <- factor(mean_lines$Phasing,
                             levels = c("True", "NoGE_2k", "WithGE_2k", "NoGE_50k", "WithGE_50k", "Real"))

mean_lines <- mean_lines |> mutate(PhasingPlot = recode(Phasing, 
                                        "NoGE_2k" = "Sim_NoGE_2K", "NoGE_50k" = "Sim_NoGE_50K", 
                                        "WithGE_2k" = "Sim_WithGE_2K", "WithGE_50k" = "Sim_WithGE_50K", 
                                        "True" = "Sim_True", "Real" = "Real"))
densities <- densities |> mutate(PhasingPlot = recode(Phasing, 
                                        "NoGE_2k" = "Sim_NoGE_2K", "NoGE_50k" = "Sim_NoGE_50K", 
                                        "WithGE_2k" = "Sim_WithGE_2K", "WithGE_50k" = "Sim_WithGE_50K", 
                                        "True" = "Sim_True", "Real" = "Real"))
summary_density <- summary_density |> mutate(PhasingPlot = recode(Phasing, 
                                        "NoGE_2k" = "Sim_NoGE_2K", "NoGE_50k" = "Sim_NoGE_50K", 
                                        "WithGE_2k" = "Sim_WithGE_2K", "WithGE_50k" = "Sim_WithGE_50K", 
                                        "True" = "Sim_True", "Real" = "Real"))

# Keep only the plotted rows (plot_pedigrees)
densities <- densities %>% filter(!is.na(Route))
summary_density <- summary_density %>% filter(!is.na(Route))
mean_lines <- mean_lines %>% filter(!is.na(Route))

# Scale each panel's curves so that its mean curve peaks at 1: peak heights differ ~100-fold between panels
# (true haplotypes and 50k give very narrow MS distributions), so on a common density axis most panels looked flat.
# The x axis is free per column (data set) for the same reason.
peak <- summary_density %>% group_by(Route, Phasing, Path) %>% summarise(peak = max(mean_y, na.rm = TRUE), .groups = "drop")
summary_density <- summary_density %>% left_join(peak, by = c("Route", "Phasing", "Path")) %>%
  mutate(mean_y = mean_y / peak, sem = sem / peak)
densities <- densities %>% left_join(peak, by = c("Route", "Phasing", "Path")) %>% mutate(y = y / peak)

# The densities share one x grid, so a free x axis alone does not zoom: cut each column (data set) to the range
# of its own MS values, padded by 10%, so the narrow 50K / true-haplotype distributions are not squeezed.
ms_range <- bind_rows(lapply(list(df_long_R1, df_long_R2, df_long_R1_real, df_long_R2_real),
                             function(d) data.frame(Phasing = as.character(d$Phasing), MS = d$MS)[
                               d$Pedigree %in% c(plot_pedigrees, "True"), ])) %>%   # plotted rows only
  mutate(PhasingPlot = recode(gsub("Phased_", "", Phasing),
                              "NoGE_2k" = "Sim_NoGE_2K", "NoGE_50k" = "Sim_NoGE_50K",
                              "WithGE_2k" = "Sim_WithGE_2K", "WithGE_50k" = "Sim_WithGE_50K",
                              "True" = "Sim_True", "Real" = "Real")) %>%
  group_by(PhasingPlot) %>%
  summarise(lo = min(MS, na.rm = TRUE), hi = max(MS, na.rm = TRUE), .groups = "drop") %>%
  mutate(pad = 0.1 * (hi - lo), lo = lo - pad, hi = hi + pad,
         PhasingPlot = factor(PhasingPlot, levels = levels(densities$PhasingPlot)))
densities <- densities %>% left_join(ms_range, by = "PhasingPlot") %>% filter(x >= lo, x <= hi)
summary_density <- summary_density %>% left_join(ms_range, by = "PhasingPlot") %>% filter(x >= lo, x <= hi)

MS_plot <- ggplot() +
  geom_line(
    data = densities,
    aes(x = x, y = y,
        group = interaction(Rep, Path),
        color = Path),
    alpha = 0.3
  ) +
  facet_grid(rows = vars(Route), cols = vars(PhasingPlot), scales = "free_x") +
  geom_vline(xintercept = 0, colour = "grey40", linewidth = 0.6) +   # expected MS = 0
    geom_vline(
    data = mean_lines,
    aes(xintercept = mean_value, color = Path),
    linetype = "dashed",
    linewidth = 1
  ) +
  geom_ribbon(
    data = summary_density,
    aes(x = x,
        ymin = mean_y - sem,
        ymax = mean_y + sem,
        fill = Path),
    alpha = 0.25
  ) +
  geom_line(
    data = summary_density,
    aes(x = x, y = mean_y, color = Path),
    linewidth = 1.2
  ) + 
  scale_colour_manual("", values = c("#4E79A7", "#E15759"), labels = c("Paternal", "Maternal")) +
  scale_fill_manual("", values = c("#4E79A7", "#E15759"), labels = c("Paternal", "Maternal")) +
  labs(x = "Mendelian sampling",
       y = "Density") +
  # Three symmetric breaks inside each column's range (n.breaks = 3 often put the outer breaks outside the
  # range, leaving only "0"; edge labels also ran into the next column)
  scale_x_continuous(breaks = function(lim) { b <- signif(0.6 * min(abs(lim)), 1); c(-b, 0, b) }) +
  theme_bw(base_size = 20) +
  theme(legend.position = "top")

png("MS_plot.png", width = 1400, height = 600)
grid::grid.draw(MS_plot)
dev.off()


###########################################################################
# Opposing-allele rate of the assigned haplotypes (Mendelian inconsistencies)
###########################################################################
# opposing rate = markers where the parent is homozygous and the assigned haplotype carries the other
# allele / markers where the parent is homozygous. Pooled per replicate by summing the counts over
# workers, then mean and sd over replicates (real data: one "replicate").
opposing_long <- function(df, route) {
  sides <- sub("_n_hom$", "", grep("_n_hom$", names(df), value = TRUE))
  if (length(sides) == 0) stop("No opposing-allele counts in the ", route, " step-6 results - rerun step 6")
  do.call(rbind, lapply(sides, function(side) data.frame(
    Route = route, Rep = df$Rep, Pedigree = df$Pedigree, Phasing = df$Phasing, Path = side,
    n_hom = df[[paste0(side, "_n_hom")]], n_opposing = df[[paste0(side, "_n_opposing")]])))
}
opp <- rbind(opposing_long(Route1_Mendelian_sim_df_all, "Route1"), opposing_long(Route2_Mendelian_sim_df_all, "Route2"),
             opposing_long(Route1_Gametic_Slov, "Route1"), opposing_long(Route2_Gametic_Slov, "Route2"))

opposing_summary <- opp %>%
  group_by(Route, Pedigree, Phasing, Path, Rep) %>%
  summarise(opposing_rate = sum(n_opposing, na.rm = TRUE) / sum(n_hom, na.rm = TRUE), .groups = "drop") %>%
  group_by(Route, Pedigree, Phasing, Path) %>%
  summarise(nRep = n(),
            mean_opposing_pct = 100 * mean(opposing_rate),
            sd_opposing_pct = 100 * sd(opposing_rate),
            .groups = "drop")
print(opposing_summary)
write.csv(opposing_summary, "Opposing_rate_summary.csv", row.names = FALSE, quote = FALSE)

