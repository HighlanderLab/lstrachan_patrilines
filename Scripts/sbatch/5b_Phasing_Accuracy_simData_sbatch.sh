#!/bin/bash
#
#SBATCH --job-name=5b_Phasing_Accuracy_simData__REP_
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16GB
#SBATCH --time=10:00:00
#SBATCH --output=log/%x.out
#SBATCH --error=log/%x.err


# Initialise the environment modules
. /etc/profile.d/modules.sh
source ~/.bashrc
eval "$(conda shell.bash hook)"
conda activate AlphaAssign_SIMplyBee


# Run the program (needs steps 3 incl. noPed, 4 and 5 for this replicate)
Rscript /home/jo319kis/Projects/Honeybee_patriline_paper/Scripts/5b_Phasing_Accuracy_simData.R _REP_ "/home/jo319kis/Projects/Honeybee_patriline_paper"
