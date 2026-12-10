#!/bin/bash
#
# Step 5 on the noPed phasing, Route 2 ONLY (5_Haplotype_ParentAssignments_noPed_simData.R ... Route2), one replicate.
# Route 1 noPed is taken from the existing Pipeline/5_Haplotype_ParentAssignments_noPed.RData (stops if it is
# missing there or was run on different inputs). Output is saved after every Route-2 condition.
# Submit all replicates with 5_Haplotype_ParentAssignment_noPed_Route2_simData_sbatch_loop.sh
#
#SBATCH --job-name=5_Haplotype_ParentAssignment_noPed_Route2_simData__REP_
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
Rscript /home/jo319kis/Projects/Honeybee_patriline_paper/Scripts/5_Haplotype_ParentAssignments_noPed_simData.R _REP_ "/home/jo319kis/Projects/Honeybee_patriline_paper" "/home/jo319kis/bin" Route2
