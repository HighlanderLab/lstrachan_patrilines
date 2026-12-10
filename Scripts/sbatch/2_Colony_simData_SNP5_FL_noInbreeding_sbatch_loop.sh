#!/bin/bash
# Submits Colony on SNP5 (50k), full likelihood without inbreeding, for every replicate, NoGE and WithGE as
# separate jobs (20 jobs). Output: SimRep<rep>/Data/Colony_FL_noInbreeding (own Timing5.csv there).
# Independent of the pairwise SNP5 run (2_Colony_simData_SNP5_sbatch_loop.sh -> Data/Colony).
# Run from Scripts/sbatch:  bash 2_Colony_simData_SNP5_FL_noInbreeding_sbatch_loop.sh

nRep=10

for rep in $(seq 1 ${nRep})
do
    for method in NoGE WithGE
    do
        job=sbatch_reps/2_Colony_simData_SNP5_FL_noInbreeding_sbatch_${method}_${rep}.sh
        sed -e "s/_REP_/${rep}/g" -e "s/_METHOD_/${method}/g" 2_Colony_simData_SNP5_FL_noInbreeding_sbatch.sh > ${job}
        sbatch ${job}
    done
done
