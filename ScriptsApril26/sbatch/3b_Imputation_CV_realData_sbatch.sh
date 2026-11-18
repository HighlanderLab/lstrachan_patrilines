#!/bin/bash
#
#SBATCH --job-name=3b_ImputationCV_real__PED_
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24GB
#SBATCH --time=200:00:00
#SBATCH --output=log/%x.out
#SBATCH --error=log/%x.err


# Initialise the environment modules
. /etc/profile.d/modules.sh
source ~/.bashrc
eval "$(conda shell.bash hook)"
conda activate AlphaAssign_SIMplyBee


# 10-fold masking CV of Beagle imputation, real data, one pedigree
# Args: workingDir softwareDir Ped nFolds seed nthreads
Rscript /home/jo319kis/Projects/Honeybee_patriline_paper/ScriptsApril26/3b_Imputation_CV_realData.R "/home/jo319kis/Projects/Honeybee_patriline_paper" "/home/jo319kis/bin" _PED_ 10 2026 ${SLURM_CPUS_PER_TASK}
