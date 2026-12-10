#!/bin/bash
#
#SBATCH --job-name=8_Summarise_PatrilineOutput_simData
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16GB
#SBATCH --time=100:00:00
#SBATCH --output=log/%x.out
#SBATCH --error=log/%x.err


# Initialise the environment modules
. /etc/profile.d/modules.sh
source ~/.bashrc
eval "$(conda shell.bash hook)"
conda activate AlphaAssign_SIMplyBee


# Run the program
# 8_Summarise_patrilines_simData.R takes no arguments: it uses getwd() as workingDir and loops over SimRep1-10 itself
cd /home/jo319kis/Projects/Honeybee_patriline_paper
Rscript /home/jo319kis/Projects/Honeybee_patriline_paper/Scripts/8_Summarise_patrilines_simData.R
