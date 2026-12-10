#!/bin/bash
#
#SBATCH --job-name=8_Summarise_Phasing_Accuracy_simData
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8GB
#SBATCH --time=02:00:00
#SBATCH --output=log/%x.out
#SBATCH --error=log/%x.err


# Initialise the environment modules
. /etc/profile.d/modules.sh
source ~/.bashrc
eval "$(conda shell.bash hook)"
conda activate AlphaAssign_SIMplyBee


# Run the program (after 5b has run for all replicates). Writes to Outputs_PhasingAccuracy/
Rscript /home/jo319kis/Projects/Honeybee_patriline_paper/Scripts/8_Summarise_Phasing_Accuracy_simData.R "/home/jo319kis/Projects/Honeybee_patriline_paper" 10
