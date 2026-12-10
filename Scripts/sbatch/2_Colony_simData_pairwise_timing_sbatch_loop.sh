#!/bin/bash
# Submits the pairwise-likelihood Colony timing runs (SNP1-4, NoGE + WithGE) for every replicate.
# Run from Scripts/sbatch:  bash 2_Colony_simData_pairwise_timing_sbatch_loop.sh
# Then rerun step 9 (9_Summarise_pedigreeReconstruction.R) to get the timing tables.

nRep=10

for rep in $(seq 1 ${nRep})
do
    sed "s/_REP_/${rep}/g" 2_Colony_simData_pairwise_timing_sbatch.sh > sbatch_reps/2_Colony_simData_pairwise_timing_sbatch_${rep}.sh
    sbatch sbatch_reps/2_Colony_simData_pairwise_timing_sbatch_${rep}.sh
done
