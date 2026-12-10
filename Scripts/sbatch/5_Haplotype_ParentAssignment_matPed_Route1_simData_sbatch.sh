#!/bin/bash
#
# Step 5, Route 1 on the matPed phasing (5_Haplotype_ParentAssignments_matPed_Route1_simData.R), one replicate.
# Writes Pipeline/5_Haplotype_ParentAssignments_matPed_Route1.RData (saved after every condition);
# the main step-5 outputs are not touched.
# Submit all replicates with 5_Haplotype_ParentAssignment_matPed_Route1_simData_sbatch_loop.sh
#
#SBATCH --job-name=5_Haplotype_ParentAssignment_matPed_Route1_simData__REP_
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
Rscript /home/jo319kis/Projects/Honeybee_patriline_paper/Scripts/5_Haplotype_ParentAssignments_matPed_Route1_simData.R _REP_ "/home/jo319kis/Projects/Honeybee_patriline_paper" "/home/jo319kis/bin"
