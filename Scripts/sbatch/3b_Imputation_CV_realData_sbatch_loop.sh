# One job per pedigree (3 jobs)

for PED in matPed recPed noPed
do
  sed "s/_PED_/${PED}/g" 3b_Imputation_CV_realData_sbatch.sh > sbatch_reps/3b_Imputation_CV_realData_sbatch_${PED}.sh
  sbatch sbatch_reps/3b_Imputation_CV_realData_sbatch_${PED}.sh
done
