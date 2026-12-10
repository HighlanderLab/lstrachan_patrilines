#!/bin/bash
# Submits step 5, Route 1 on the matPed phasing, for every replicate.
# Run from Scripts/sbatch:  bash 5_Haplotype_ParentAssignment_matPed_Route1_simData_sbatch_loop.sh

nRep=10

for rep in $(seq 1 ${nRep})
do
    sed "s/_REP_/${rep}/g" 5_Haplotype_ParentAssignment_matPed_Route1_simData_sbatch.sh > sbatch_reps/5_Haplotype_ParentAssignment_matPed_Route1_simData_sbatch_${rep}.sh
    sbatch sbatch_reps/5_Haplotype_ParentAssignment_matPed_Route1_simData_sbatch_${rep}.sh
done
