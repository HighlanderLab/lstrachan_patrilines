#!/bin/bash
# Submits Colony on SNP5 (50k), pairwise-likelihood mode, for every replicate, NoGE and WithGE as separate jobs
# (SNP1-4 are not resubmitted). First check the result of 2_Colony_simData_pairwise_check_sbatch.sh.
# Run from Scripts/sbatch:  bash 2_Colony_simData_SNP5_sbatch_loop.sh
# Then, when all have finished: bash 2_Colony_simData_processOutput_sbatch_loop.sh

nRep=10

for rep in $(seq 1 ${nRep})
do
    for method in NoGE WithGE
    do
        sed -e "s/_REP_/${rep}/g" -e "s/_METHOD_/${method}/g" 2_Colony_simData_SNP5_sbatch.sh > sbatch_reps/2_Colony_simData_SNP5_sbatch_${method}_${rep}.sh
        sbatch sbatch_reps/2_Colony_simData_SNP5_sbatch_${method}_${rep}.sh
    done
done
