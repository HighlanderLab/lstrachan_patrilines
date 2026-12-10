#!/bin/bash
#
#SBATCH --job-name=7_DeterminingPatrilines_PatFatSis_Route1__PHASING___REP__GETYPE__Snp_SNPARRAY_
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
Rscript /home/jo319kis/Projects/Honeybee_patriline_paper/Scripts/7_DeterminingPatrilines_PatFatSis_Route1_simData.R _REP_ "/home/jo319kis/Projects/Honeybee_patriline_paper" _TRUEDATA_ _GETYPE_ _SNPARRAY_ _PHASING_
