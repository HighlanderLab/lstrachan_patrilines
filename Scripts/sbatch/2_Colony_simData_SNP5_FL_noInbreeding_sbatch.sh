#!/bin/bash
#
# Colony on SNP5 (50k), FULL LIKELIHOOD WITHOUT INBREEDING (2-2_Colony_simData_SNP5.R), one replicate x one data set
# (NoGE or WithGE, filled in by the loop). Writes to SimRep<rep>/Data/Colony_FL_noInbreeding only; the pairwise SNP5
# run in Data/Colony (2_Colony_simData_SNP5_sbatch.sh) is not touched, so both can run at the same time.
# Submit all with 2_Colony_simData_SNP5_FL_noInbreeding_sbatch_loop.sh
#
#SBATCH --job-name=2_Colony_simData_SNP5_FL_noInbr__METHOD___REP_
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16GB
#SBATCH --time=200:00:00
#SBATCH --output=log/%x.out
#SBATCH --error=log/%x.err


# Initialise the environment modules
. /etc/profile.d/modules.sh
source ~/.bashrc
eval "$(conda shell.bash hook)"
conda activate AlphaAssign_SIMplyBee


# Run the program
Rscript /home/jo319kis/Projects/Honeybee_patriline_paper/Scripts/2-2_Colony_simData_SNP5.R _REP_ "/home/jo319kis/Projects/Honeybee_patriline_paper" "/home/jo319kis/bin" _METHOD_ 0 Data/Colony_FL_noInbreeding
