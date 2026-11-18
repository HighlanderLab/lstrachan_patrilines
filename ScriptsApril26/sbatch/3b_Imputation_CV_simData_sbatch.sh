#!/bin/bash
#
#SBATCH --job-name=3b_ImputationCV_sim__REP___GE___ARR___PED_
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


# 10-fold masking CV of Beagle imputation for one replicate x GE x array x pedigree
# Args: Rep workingDir softwareDir GE Array Ped nFolds seed nthreads
# Resumable: finished folds are kept in SimRep<rep>/Outputs/ImputationCV/tmp_<GE>_<Array>_<Ped>/fold<k>.rds
Rscript /home/jo319kis/Projects/Honeybee_patriline_paper/ScriptsApril26/3b_Imputation_CV_simData.R _REP_ "/home/jo319kis/Projects/Honeybee_patriline_paper" "/home/jo319kis/bin" _GE_ _ARR_ _PED_ 10 2026 ${SLURM_CPUS_PER_TASK}
