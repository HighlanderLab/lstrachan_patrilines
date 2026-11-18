# One job per replicate x GE x array x pedigree (10 x 2 x 2 x 3 = 120 jobs)

nRep=10

for rep in $(seq 1 ${nRep})
do
  for GE in NoGE WithGE
  do
    for ARR in 2k 50k
    do
      for PED in matPed recPed noPed
      do
        sed -e "s/_REP_/${rep}/g" -e "s/_GE_/${GE}/g" -e "s/_ARR_/${ARR}/g" -e "s/_PED_/${PED}/g" \
          3b_Imputation_CV_simData_sbatch.sh > sbatch_reps/3b_Imputation_CV_simData_sbatch_${rep}_${GE}_${ARR}_${PED}.sh
        sbatch sbatch_reps/3b_Imputation_CV_simData_sbatch_${rep}_${GE}_${ARR}_${PED}.sh
      done
    done
  done
done
