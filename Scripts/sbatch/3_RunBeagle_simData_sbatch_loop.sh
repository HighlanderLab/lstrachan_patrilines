# Usage: bash 3_RunBeagle_simData_sbatch_loop.sh [pedigrees]
#   pedigrees: comma-separated subset of matPed,recPed,noPed (default: all three)
#   e.g. "bash 3_RunBeagle_simData_sbatch_loop.sh noPed" adds only the no-pedigree runs.
nRep=10
PEDS=${1:-matPed,recPed,noPed}
PEDTAG=${PEDS//,/-}

for rep in $(seq 1 ${nRep}) 
do
    sed -e "s/_REP_/${rep}/g" -e "s/_PEDS_/${PEDS}/g" -e "s/_PEDTAG_/${PEDTAG}/g" 3_RunBeagle_simData_sbatch.sh > sbatch_reps/3_RunBeagle_simData_sbatch_${rep}_${PEDTAG}.sh
    sbatch sbatch_reps/3_RunBeagle_simData_sbatch_${rep}_${PEDTAG}.sh
done
