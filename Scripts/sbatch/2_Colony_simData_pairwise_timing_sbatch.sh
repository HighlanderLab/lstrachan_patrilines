#!/bin/bash
#
# Colony in pairwise-likelihood mode on SNP1-4, NoGE then WithGE, one replicate, to record Colony's pairwise
# runtime (the SNP1-4 times in Timing.csv are of the full-likelihood runs). Writes SimRep<rep>/Data/Colony_PLS/
# and SimRep<rep>/Outputs/Colony/Timing_pairwise.csv; Data/Colony (the reported results) is not touched.
# One job per replicate, so NoGE and WithGE never write Timing_pairwise.csv at the same time.
# Submit all with 2_Colony_simData_pairwise_timing_sbatch_loop.sh
#
#SBATCH --job-name=2_Colony_simData_pairwise_timing__REP_
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16GB
#SBATCH --time=06:00:00
#SBATCH --output=log/%x.out
#SBATCH --error=log/%x.err


# Initialise the environment modules
. /etc/profile.d/modules.sh
source ~/.bashrc
eval "$(conda shell.bash hook)"
conda activate AlphaAssign_SIMplyBee


# Run the program
Rscript /home/jo319kis/Projects/Honeybee_patriline_paper/Scripts/2-2_Colony_simData_pairwise.R _REP_ "/home/jo319kis/Projects/Honeybee_patriline_paper" "/home/jo319kis/bin" both 1,2,3,4 Data/Colony_PLS
