#!/bin/bash
#
# One-off check (rep 1, NoGE, SNP4): does Colony in pairwise-likelihood mode give the same PairwisePaternity as the
# pairwise step of the full-likelihood run (Data/Colony/NoGE_SNP4.PairwisePaternity)? Writes to
# SimRep1/Data/Colony_PLS_check only; Data/Colony and the Timing files are not touched. Also shows the PLS runtime.
# Run from Scripts/sbatch:  sbatch 2_Colony_simData_pairwise_check_sbatch.sh
#
#SBATCH --job-name=2_Colony_simData_pairwise_check_1_NoGE_SNP4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16GB
#SBATCH --time=24:00:00
#SBATCH --output=log/%x.out
#SBATCH --error=log/%x.err


# Initialise the environment modules
. /etc/profile.d/modules.sh
source ~/.bashrc
eval "$(conda shell.bash hook)"
conda activate AlphaAssign_SIMplyBee


# Run the program
Rscript /home/jo319kis/Projects/Honeybee_patriline_paper/Scripts/2-2_Colony_simData_pairwise.R 1 "/home/jo319kis/Projects/Honeybee_patriline_paper" "/home/jo319kis/bin" NoGE 4 Data/Colony_PLS_check
