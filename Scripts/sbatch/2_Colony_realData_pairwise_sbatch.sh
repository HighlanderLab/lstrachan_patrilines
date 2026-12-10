#!/bin/bash
#
# Colony in pairwise-likelihood (PLS) mode on the real data, to record Colony's pairwise runtime on the cluster
# (same as the simulated pairwise timing runs: 1 CPU). Same settings as the full-likelihood run; writes
# Real_data/Data/Colony_PLS/ and Real_data/Outputs/Colony/Timing_pairwise.csv (read by step 9).
# Data/Colony (the reported results) is not touched. Local test 2026-12-10: PairwisePaternity byte-identical
# to the full-likelihood run's.
# For the MAF > 0.3 set, replace the working directory with .../Honeybee_patriline_paper/RealMAF03
#
#SBATCH --job-name=2_Colony_realData_pairwise
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16GB
#SBATCH --time=02:00:00
#SBATCH --output=log/%x.out
#SBATCH --error=log/%x.err


# Initialise the environment modules
. /etc/profile.d/modules.sh
source ~/.bashrc
eval "$(conda shell.bash hook)"
conda activate AlphaAssign_SIMplyBee


# Run the program
Rscript /home/jo319kis/Projects/Honeybee_patriline_paper/Scripts/2-2_Colony_realData.R "/home/jo319kis/Projects/Honeybee_patriline_paper" "/home/jo319kis/bin" PLS
