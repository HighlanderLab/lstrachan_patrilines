#!/bin/bash
# Submits step 5 and step 5b for every replicate in one go.
# Each replicate's 5b waits for that replicate's step 5 (afterok: runs only if step 5 succeeded),
# and the step-8 phasing summary waits for all 5b jobs.
# Run from Scripts/sbatch:  bash 5_and_5b_simData_sbatch_loop.sh

nRep=10
jobs_5b=()

for rep in $(seq 1 ${nRep})
do
    sed "s/_REP_/${rep}/g" 5_Haplotype_ParentAssignment_simData_sbatch.sh > sbatch_reps/5_Haplotype_ParentAssignment_simData_sbatch_${rep}.sh
    sed "s/_REP_/${rep}/g" 5b_Phasing_Accuracy_simData_sbatch.sh > sbatch_reps/5b_Phasing_Accuracy_simData_sbatch_${rep}.sh

    id5=$(sbatch --parsable sbatch_reps/5_Haplotype_ParentAssignment_simData_sbatch_${rep}.sh)
    id5b=$(sbatch --parsable --dependency=afterok:${id5} sbatch_reps/5b_Phasing_Accuracy_simData_sbatch_${rep}.sh)
    jobs_5b+=(${id5b})
    echo "Rep ${rep}: step 5 job ${id5}, step 5b job ${id5b} (after ${id5})"
done

# Phasing-accuracy summary over all replicates, after every 5b job has finished successfully
dep=$(IFS=:; echo "${jobs_5b[*]}")
id8=$(sbatch --parsable --dependency=afterok:${dep} 8_Summarise_Phasing_Accuracy_simData_sbatch.sh)
echo "Step 8 phasing summary: job ${id8} (after all 5b jobs)"
