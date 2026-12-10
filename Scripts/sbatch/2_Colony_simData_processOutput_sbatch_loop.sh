nRep=10

for rep in $(seq 1 ${nRep}) 
do
    sed "s/_REP_/${rep}/g" 2_Colony_simData_processOutput_sbatch.sh > sbatch_reps/2_Colony_simData_processOutput_sbatch_${rep}.sh
    sbatch sbatch_reps/2_Colony_simData_processOutput_sbatch_${rep}.sh
done