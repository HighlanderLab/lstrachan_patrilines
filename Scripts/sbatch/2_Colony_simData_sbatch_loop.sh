nRep=10

for rep in $(seq 1 ${nRep}) 
do
    sed "s/_REP_/${rep}/g" 2_Colony_simData_sbatch.sh > sbatch_reps/2_Colony_simData_sbatch_${rep}.sh
    sbatch sbatch_reps/2_Colony_simData_sbatch_${rep}.sh

    # SNP5: pairwise-likelihood mode, NoGE and WithGE as separate jobs (see 2_Colony_simData_SNP5_sbatch_loop.sh to submit only SNP5)
    for method in NoGE WithGE
    do
        sed -e "s/_REP_/${rep}/g" -e "s/_METHOD_/${method}/g" 2_Colony_simData_SNP5_sbatch.sh > sbatch_reps/2_Colony_simData_SNP5_sbatch_${method}_${rep}.sh
        sbatch sbatch_reps/2_Colony_simData_SNP5_sbatch_${method}_${rep}.sh
    done
done
