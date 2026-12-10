#######################################################################################################################
#************ Calculating Gametic Mendelian Sampling Values *************
#######################################################################################################################

# To assess the accuracy of haplotype parent-of-origin assignments, we calculated the 
# gametic Mendelian sampling values using both simulated and real data.
#
# According to Wright's pedigree model (Wright, 1921), the genetic value of an individual (g_i)
# is the sum of the average of their parental genetic values and a Mendelian sampling term (r_i):
#
#   g_i = 0.5 * g_m(i) + 0.5 * g_p(i) + r_i
#
# Here, g_m(i) and g_p(i) represent the genetic values of the mother and father, respectively.
# The term r_i captures the deviation due to Mendelian sampling (random inheritance).
#
# For our analysis, we extended this model to the haplotype level to evaluate deviations more precisely.
# We separated the maternal and paternal contributions as follows:
#
#   g_i_maternal = 0.5 * g_m(i)_1 + 0.5 * g_m(i)_2 + r_i_maternal
#   g_i_paternal = 0.5 * g_p(i)_1 + 0.5 * g_p(i)_2 + r_i_paternal
#
# This allows us to isolate the Mendelian sampling deviations (r_i_maternal and r_i_paternal)
# for each parent, using phased haplotype information.

############################################################################################################
#**••• Functions and library  •••**
############################################################################################################


rm(list=ls())

args = commandArgs(trailingOnly=TRUE)
workingDir = args[1]
softwareDir = args[2]
pathToPlink <- softwareDir 
pathToBeagle <- softwareDir


setwd(paste0(workingDir, "/Real_data/"))

print("Current working directory:")
print(getwd())

library(ggplot2)
library(gridExtra)
library(cowplot) 

source(paste0(workingDir, "/Scripts/6_Checking_Gametic_MendelianSampling_Values_functions.R"))
############################################################################################################
#**••• Get the file we need to run •••**
############################################################################################################

#LOAD Rdata from script 7_Haplotype_ParentAssignments
load("Pipeline/5_Haplotype_ParentAssignments.RData")
#Needs to contain the mat and rec pedigrees (including the filtered ones), true haplotypes, map files, and the assigned haplotypes for Route1 and Route2. 

#--- Real Pedigrees --- 

# Pedigree prior to ped reconstruction
colnames(Slov_pedigree_mat) <- c("id","dpc","mother")
colnames(Slov_pedigree_mat_filtered) <- c("id", "dpc", "mother")

#Pedigree After reconstruction
colnames(Slov_pedigree_rec) <- c("id","dpc","mother")
colnames(Slov_pedigree_rec_filter) <- c("id", "dpc", "mother")

# --- Real assigned haplotypes from 7_Haplotype_ParentAssignments script 
#Route1_Real
#Route2_Real


############################################################################################################
#**••• Route 1 - with reconstructed pedigree and both parents info •••**
############################################################################################################

#** REAL DATA **|
Route1_Gametic_Slov <- calculate_gametic_relatedness_R1(sorted_offspring_haplotypes = Route1_Real$results_flipped, all_haplotypes = Slov_PhasedHaplotypes_recPed, pedigree = Slov_pedigree_rec_filter)
Route1_Gametic_Slov$Phasing <- "Real"

dir.create("Outputs/MendelianSampling")
save(Route1_Gametic_Slov, file = "Outputs/MendelianSampling/Route1_Mend.Rdata")

#•• Plotting ••
Plotting_Gametic_R1(df = Route1_Gametic_Slov, phased_type = c("Real"), plotting_styles = "density")
Route1_plot <- Plotting_Gametic_R1(df = rbind(Route1_Gametic_Slov), phased_type = c("Real"), plotting_styles = "density")

ggsave(plot = Route1_plot, filename = "Outputs/MendelianSampling/Route1.png", width = 25, height = 10)

############################################################################################################
#**••• Route 2 - with maternal pedigree and maternal info only •••**
############################################################################################################

#** REAL DATA **
Route2_Gametic_Slov <- calculate_gametic_relatedness_R2(sorted_offspring_haplotypes = Route2_Real$phased_results_flipped, all_haplotypes = Slov_PhasedHaplotypes_matPed, pedigree = Slov_pedigree_mat_filtered)
Route2_Gametic_Slov$Phasing <- "Real"

save(Route2_Gametic_Slov, file = "Outputs/MendelianSampling/Route2_Mend.Rdata")

#•• Plotting ••
Plotting_Gametic_R2(df = Route2_Gametic_Slov, phased_type = c("Real"), plotting_styles = c("density"))
Route2_plot <- Plotting_Gametic_R2(df = rbind(Route2_Gametic_Slov), phased_type = c("Real"), plotting_styles = c("density"))

ggsave(plot = Route2_plot, filename = "Outputs/MendelianSampling/Route2.png", width = 25, height = 10)

save.image(file = "Pipeline/6_Checking_Gametic_MendelianSampling.Rdata")