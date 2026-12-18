library(dplyr)

args = commandArgs(trailingOnly=TRUE)
workingDir = args[1]

setwd(workingDir)
nRep = 10

##########################################################################
#AlphaAssign
##########################################################################
alphaAssign_summary <- data.frame()
for (rep in 1:nRep) {
  print(rep)
  tmp <- read.table(paste0(workingDir, "/SimRep", rep, "/Outputs/AlphaAssign/Alpha_summary.txt"), header=T)
  tmp$Rep <- rep
  tmp$DataType = "Sim"
  alphaAssign_summary <- rbind(alphaAssign_summary, tmp)
}
nrow(alphaAssign_summary)

alphaAssign_summary$Percentage_assigned <- alphaAssign_summary$nSires_assigned / alphaAssign_summary$nOffspring * 100
alphaAssign_summary$Percentage_correct <- alphaAssign_summary$nCorrect_sires / alphaAssign_summary$nSires_assigned * 100

alphaAssign_summaryA <- 
alphaAssign_summary %>% filter(DataType == "Sim") %>% group_by(DataType, Test, SNP_group, Software) %>%
  summarise(Percentage_assigned_mean = mean(Percentage_assigned, na.rm=T),
            Percentage_assigned_sd = sd(Percentage_assigned, na.rm=T),
            Percentage_correct_mean = mean(Percentage_correct, na.rm=T),
            Percentage_correct_sd = sd(Percentage_correct, na.rm=T))

alphaAssign_real <- read.table("Real_data/Outputs/AlphaAssign/Alpha_summary.txt", header=T)

alphaAssign_results <- rbind(alphaAssign_summaryA, 
                      data.frame(DataType = "Real", Test = "Real", SNP_group = NA, Software = "AlphaAssign", 
                       Percentage_assigned_mean = alphaAssign_real$nSires_assigned / alphaAssign_real$nOffspring * 100, Percentage_assigned_sd = NA, 
                       Percentage_correct_mean = NA, Percentage_correct_sd = NA))


##########################################################################
#KING
##########################################################################
king_summary <- data.frame()
for (rep in 1:nRep) {
  print(rep)
  tmp <- read.table(paste0(workingDir, "/SimRep", rep, "/Outputs/KING/KING_summary.txt"), header=T)
  tmp$Rep <- rep
  tmp$DataType <- "Sim"
  king_summary <- rbind(king_summary, tmp)
}
nrow(king_summary)

king_summary$Percentage_assigned <- king_summary$nDPQs_assigned / king_summary$nWorkers * 100
king_summary$Percentage_correct <- king_summary$nDPQs_correct / king_summary$nDPQs_assigned * 100

king_summaryA <- king_summary %>% filter(DataType == "Sim") %>% group_by(DataType, Test, SNP_group, Software) %>%
  summarise(Percentage_assigned_mean = mean(Percentage_assigned, na.rm=T),
            Percentage_assigned_sd = sd(Percentage_assigned, na.rm=T),
            Percentage_correct_mean = mean(Percentage_correct, na.rm=T),
            Percentage_correct_sd = sd(Percentage_correct, na.rm=T))

king_real <- read.csv(paste0(workingDir, "/Real_data/Outputs/KING/KING_summary.txt"))

king_results <- rbind(king_summaryA, 
                      data.frame(DataType = "Real", Test = "Real", SNP_group = NA, Software = "KING", 
                       Percentage_assigned_mean = king_real$nDPQs_assigned / king_real$nOffspring * 100, 
                       Percentage_assigned_sd = NA, 
                       Percentage_correct_mean = NA, Percentage_correct_sd = NA))


##########################################################################
#Sequoia
##########################################################################
sequoia_summary <- data.frame()
for (rep in 1:nRep) {
  file = paste0(workingDir, "/SimRep", rep, "/Outputs/Sequoia/SequoiaTable.csv")
  if (file.exists(file)) {
    print(rep)
    tmp <- read.csv(file)
    tmp$Rep <- rep
    tmp$DataType = "Sim"
    sequoia_summary <- rbind(sequoia_summary, tmp)
  }
}
nrow(sequoia_summary)

sequoia_summary$Percentage_assigned <- sequoia_summary$nSires_assigned / sequoia_summary$nOffspring * 100
sequoia_summary$Percentage_correct <- sequoia_summary$nCorrect_sires / sequoia_summary$nSires_assigned * 100

sequoia_summaryA <- 
sequoia_summary %>% filter(DataType == "Sim") %>% group_by(DataType, Test, SNP_group, Software) %>%
  summarise(Percentage_assigned_mean = mean(Percentage_assigned, na.rm=T),
            Percentage_assigned_sd = sd(Percentage_assigned, na.rm=T),
            Percentage_correct_mean = mean(Percentage_correct, na.rm=T),
            Percentage_correct_sd = sd(Percentage_correct, na.rm=T))

sequoia_real <- read.csv(paste0(workingDir, "/Real_data/Outputs/Sequoia/Real_SequoiaTable.csv"), header=T)

sequoia_results <- rbind(sequoia_summaryA, data.frame(DataType = "Real", Test = "Real", SNP_group = NA, Software = "Sequoia", 
                                                     Percentage_assigned_mean = sequoia_real$nSires_assigned / sequoia_real$nOffspring * 100, 
                                                     Percentage_assigned_sd = NA, 
                                                     Percentage_correct_mean = NA, Percentage_correct_sd = NA))


##########################################################################
#Colony
##########################################################################
colony_summary <- data.frame()
for (rep in 1:nRep) {
  file = paste0(workingDir, "/SimRep", rep, "/Outputs/Colony/Colony_summary.csv")
  if (file.exists(file)) {
    print(rep)
    tmp <- read.csv(file)
    tmp$Rep <- rep
    tmp$DataType = "Sim"
    tmp$Software <- "Colony"
    colony_summary <- rbind(colony_summary, tmp)
  }
}
nrow(colony_summary)
colony_summary <- colony_summary |> rename(Test = Method) |> rename(SNP_group = SNP)

# Two Colony results (2026-12-11): "Colony final" = the full-likelihood configuration (.Paternity, reported) and
# "Colony pairwise" = Colony's pairwise parentage step (.PairwisePaternity; identical in FL and PLS runs, so at 50K,
# where FL did not finish, it comes from the PLS run). Plotted with the same colour, pairwise more transparent.
if (!all(c("nAssigned_Sires_pairwise", "nCorrect_Sires_pairwise") %in% names(colony_summary))) {
  stop("Colony_summary.csv has no pairwise columns - rerun 2-2_Colony_process_output.R")
}
colony_summary <- bind_rows(
  colony_summary |> mutate(Software = "Colony final", nA = nAssigned_Sires, nC = nCorrect_Sires),
  colony_summary |> mutate(Software = "Colony pairwise", nA = nAssigned_Sires_pairwise, nC = nCorrect_Sires_pairwise)) |>
  filter(!is.na(nA))
colony_summary$Percentage_assigned <- colony_summary$nA / colony_summary$nOffspring * 100
colony_summary$Percentage_correct <- colony_summary$nC / colony_summary$nA * 100

colony_summaryA <-
colony_summary %>% filter(DataType == "Sim") %>% group_by(DataType, Test, SNP_group, Software) %>%
  summarise(Percentage_assigned_mean = mean(Percentage_assigned, na.rm=T),
            Percentage_assigned_sd = sd(Percentage_assigned, na.rm=T),
            Percentage_correct_mean = mean(Percentage_correct, na.rm=T),
            Percentage_correct_sd = sd(Percentage_correct, na.rm=T))

colony_real <- read.csv(paste0(workingDir, "/Real_data/Outputs/Colony/Colony_summary.csv"), header=T)
if (!"nAssigned_Sires_pairwise" %in% names(colony_real)) stop("Real Colony_summary.csv has no pairwise column - rerun 2-2_Colony_process_output.R")

colony_results <- rbind(colony_summaryA,
  data.frame(DataType = "Real", Test = "Real", SNP_group = NA, Software = c("Colony final", "Colony pairwise"),
             Percentage_assigned_mean = c(colony_real$nAssigned_Sires, colony_real$nAssigned_Sires_pairwise) / colony_real$nOffspring * 100,
             Percentage_assigned_sd = NA,
             Percentage_correct_mean = NA, Percentage_correct_sd = NA))



#####################################################################################3
#Put everything together
library(ggplot2)
library(viridis)
library(tidyr)
library(patchwork)

results <- rbind(alphaAssign_results, king_results, sequoia_results, colony_results)
write.csv(results, paste0(workingDir, "/PedigreeReconstruction_results.csv"), row.names = F)

results <- read.csv(paste0(workingDir, "/PedigreeReconstruction_results.csv"))
results$SNP_array <- recode(results$SNP_group, "1" = "16", "2" = "160", "3" = "800", "4" = "2K", "5" = "50K")
resultsLongMean <- results %>% select(-c(Percentage_assigned_sd, Percentage_correct_sd)) |> 
  pivot_longer(cols = c(Percentage_assigned_mean, Percentage_correct_mean),names_to = "Measure", values_to = "Percentage_mean")
resultsLongMean$Measure <- gsub("_mean", "", resultsLongMean$Measure)

resultsLongSd <- results %>% select(-c(Percentage_assigned_mean, Percentage_correct_mean)) |> 
  pivot_longer(cols = c(Percentage_assigned_sd, Percentage_correct_sd),names_to = "Measure", values_to = "Percentage_sd")
resultsLongSd$Measure <- gsub("_sd", "", resultsLongSd$Measure)

resultsLong <- merge(resultsLongMean, resultsLongSd, by = c("DataType", "Test", "SNP_array", "Software", "Measure"))
resultsLong <- resultsLong |> mutate(
    Measure = recode(Measure,
      "Percentage_assigned" = "Assigned",
      "Percentage_correct" = "Correct"
    ))

resultsLong$SNP_array <- as.factor(resultsLong$SNP_array)
resultsLong <- resultsLong |> mutate(TestPlot = recode(Test, "NoGE" = "Sim_NoGE", "WithGE" = "Sim_WithGE", "Real" = "Real"))
resultsLong <- resultsLong |> mutate(Measure = recode(Measure, "Assigned" = "Assignment rate", "Correct" = "Assignment accuracy"))
resultsLong$Measure <- factor(resultsLong$Measure, levels = c("Assignment rate", "Assignment accuracy"))

# Colours by software; both Colony results in Colony's orange, the pairwise step more transparent (one legend)
palette <- c("AlphaAssign" = "#4E79A7", "Colony final" = "#F28E2B", "Colony pairwise" = "#F28E2B",
             "KING" = "#59A14F", "Sequoia" = "#B07AA1")
alphas <- c("AlphaAssign" = 1, "Colony final" = 1, "Colony pairwise" = 0.4, "KING" = 1, "Sequoia" = 1)
resultsLong$Software <- factor(resultsLong$Software, levels = names(palette))
table(resultsLong$Test)
pd <- position_dodge(width = 0.9)

resultsLong$SNP_array <- factor(resultsLong$SNP_array, levels = c("16", "160", "800", "2K", "50K"))
p1 <- resultsLong %>% 
  filter(DataType == "Sim") %>% 
  ggplot(aes(x = SNP_array, y = Percentage_mean, fill = Software)) +
  geom_col(aes(alpha = Software), position = pd) +
  geom_errorbar(
    aes(
      # mean +/- SD, clipped to the 0-100% range (e.g. Colony pairwise at 16 SNPs
      # WithGE: 9 of 10 reps assigned nobody, 1 rep 45% -> mean 4.5, SD 14)
      ymin = pmax(Percentage_mean - Percentage_sd, 0),
      ymax = pmin(Percentage_mean + Percentage_sd, 100)
    ),
    position = pd,
    width = 0.2
  ) +
  facet_grid(rows = vars(Measure), cols = vars(TestPlot)) +
  scale_fill_manual(values = palette, drop = FALSE) + scale_alpha_manual(values = alphas, drop = FALSE) +
  theme_bw(base_size = 18) + 
  geom_hline(yintercept = 100,
             linetype = "dashed",
             colour = "#464a4a") +
  labs(tag = "A") +
  theme(plot.tag = element_text(face = "bold"), legend.position = "none") + 
  xlab("SNP Array") + ylab("")

p2 <- resultsLong %>% 
  filter(DataType == "Real", Measure == "Assignment rate") %>%
  ggplot(aes(x = Software, y = Percentage_mean, fill = Software)) +
  geom_col(aes(alpha = Software), position = "dodge") +
  scale_fill_manual(values = palette, drop = FALSE) + scale_alpha_manual(values = alphas, drop = FALSE) +
  theme_bw(base_size = 18) + 
  facet_grid(rows = vars(Measure), cols = vars(Test)) +
  geom_hline(yintercept = 100, linetype = "dashed", colour = "#464a4a") +
  labs(tag = "B") +
  ylab("") +
  theme(plot.tag = element_text(face = "bold"), legend.position = "none")


bottom_row <- (plot_spacer() | p2 | plot_spacer()) +
  plot_layout(widths = c(0.15, 0.7, 0.15))


png(paste0(workingDir, "/PedigreeReconstruction_results.png"), width = 1300, height = 850)
(p1 / bottom_row) +
  plot_layout(heights = c(3, 1), guides = "collect") +
  plot_annotation(caption = paste("Colony final: full-likelihood configuration (no result at 50K: the runs did not finish);",
                                  "Colony pairwise: Colony's pairwise parentage step (identical in full-likelihood and pairwise-likelihood runs).")) &
  theme(legend.position = "top")
dev.off()
#################################################
#Timing
##################################################

# Colony results are its full-likelihood (FL) paternity since 2026-12-11, so Colony's times are those of the FL runs:
# SNP1-4 from Timing.csv. SNP5 has no FL time (the FL runs did not finish; Timing5.csv holds the pairwise-likelihood
# runs) and is left out. Timing_pairwise.csv (PLS runs, 2026-12-09) is not used.
nRep = 10
timing <- data.frame()
for (rep in 1:nRep) {
  print(rep)
  for (software in c("AlphaAssign", "KING", "Sequoia", "Colony")) {
    print(paste0(software, " ", rep))
    if (software == "Colony") {
      tmp <- read.csv(paste0(workingDir, "/SimRep", rep, "/Outputs/Colony/Timing.csv"))
      if (nrow(tmp) != 8 || anyDuplicated(tmp[, c("Method", "SNP_group")]) || !all(tmp$SNP_group %in% 1:4)) {
        stop("SimRep", rep, ": expected one Colony FL time per NoGE/WithGE x SNP1-4 in Timing.csv, found ", nrow(tmp), " rows")
      }
    } else {
      tmp <- read.csv(paste0(workingDir, "/SimRep", rep, "/Outputs/", software, "/Timing.csv"))
    }
    timing <- rbind(timing, tmp)
  }
}
table(timing$Rep, timing$Software)

library(ggplot2)
timingA <- timing |> 
  group_by(Method, SNP_group, Software) |> 
  summarise(mean_time = mean(Time, na.rm=T), 
            sd_time = sd(Time, na.rm=T))

timingA$SNP_group <- as.factor(timingA$SNP_group)
timing$SNP_group <- as.factor(timing$SNP_group)
timing |> ggplot(aes(x = Software, y = Time, colour = SNP_group)) + 
  geom_boxplot() +
  facet_wrap(~ Method) +
  theme_minimal()


timingA |> filter(Software == "Colony") |> mutate(mean_time = round(mean_time, 2), sd_time = round(sd_time, 2))
timing |> filter(Software == "Colony") |> filter(SNP_group == 5)

timingA |> filter(Software == "Sequoia") |> mutate(mean_time = round(mean_time, 2), sd_time = round(sd_time, 2))
timingA |> filter(Software == "KING") |> mutate(mean_time = round(mean_time, 2), sd_time = round(sd_time, 2))
timingA |> filter(Software == "AlphaAssign") |> mutate(mean_time = round(mean_time, 2), sd_time = round(sd_time, 2))

# Real Colony: time of the pairwise-likelihood run (2-2_Colony_realData.R with PLS, 2026-12-10), as for the
# simulated data. If that run has not been done, the full-likelihood run's time is used, with a warning.
timingReal <- data.frame()
colony_mode_real <- NA
for (software in c("AlphaAssign", "KING", "Sequoia", "Colony")) {
  print(paste0(software))
  f <- paste0(workingDir, "/Real_data/Outputs/", software, "/Timing.csv")
  # Colony: Timing.csv = the full-likelihood run, whose paternity is reported (Timing_pairwise.csv, PLS run, not used)
  if (software == "Colony") colony_mode_real <- "full likelihood"
  if (file.exists(f)) {
    tmp <- read.csv(f)
    print(head(tmp))
    timingReal <- rbind(timingReal, tmp)
  }
}
timingReal
timingReal$Colony_mode <- ifelse(timingReal$Software == "Colony", colony_mode_real, NA)

# Times in minutes (Colony: full-likelihood runs, SNP1-4 and real; see above)
write.csv(timing, paste0(workingDir, "/PedigreeReconstruction_timing_perRep.csv"), row.names = FALSE)
write.csv(timingA, paste0(workingDir, "/PedigreeReconstruction_timing_summary.csv"), row.names = FALSE)
write.csv(timingReal, paste0(workingDir, "/PedigreeReconstruction_timing_real.csv"), row.names = FALSE)
