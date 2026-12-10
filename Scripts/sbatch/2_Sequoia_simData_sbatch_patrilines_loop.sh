nRep=10

for rep in $(seq 1 ${nRep}) 
do
    sed "s/_REP_/${rep}/g" 2_Sequoia_simData_sbatch_patrilines.sh > sbatch_reps/2_Sequoia_simData_sbatch_patrilines_${rep}.sh
    sbatch sbatch_reps/2_Sequoia_simData_sbatch_patrilines_${rep}.sh
done