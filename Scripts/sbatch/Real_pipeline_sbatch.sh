#!/bin/bash
# Whole real-data analysis (steps 1-8) as chained SLURM jobs for one working directory.
#
# Usage (from Scripts/sbatch):  bash Real_pipeline_sbatch.sh <workingDir> <tag> [mafFinal]
#   workingDir  project folder that holds (or will hold) Real_data/ and has Scripts/ inside
#               (for a second analysis: a link to the shared scripts, e.g. RealMAF03/Scripts -> ../Scripts)
#   tag         short name used in job and log names, e.g. MAF03
#   mafFinal    optional, passed to step 1: keep only markers with MAF > mafFinal over the final samples
# Example (MAF > 0.3 analysis, decided 2026-12-04):
#   bash Real_pipeline_sbatch.sh /home/jo319kis/Projects/Honeybee_patriline_paper/RealMAF03 MAF03 0.3
#
# Raw input (newPat.ped/.map, SNP_samples_2022.csv, Real_Data_pedigree.csv) is read from the main project's
# Real_data folder (RAW below). Each job starts only when the jobs it needs have finished without error
# (--dependency=afterok); if one fails, the jobs after it stay pending (DependencyNeverSatisfied): check its log
# in log/Real_<tag>_<step>.err and scancel the rest.
#
# Dependencies:  1 -> AlphaAssign, KING, Colony;  AlphaAssign -> Sequoia, Beagle (step 3);
#                3 -> 3b (matPed, recPed, noPed) and 4;  4 -> 5;  5 -> 6 and 7;  7 -> 8

WD=$1
TAG=$2
MAF=${3:-}
SW=/home/jo319kis/bin
RAW=/home/jo319kis/Projects/Honeybee_patriline_paper/Real_data

if [ -z "${WD}" ] || [ -z "${TAG}" ]; then echo "Usage: bash Real_pipeline_sbatch.sh <workingDir> <tag> [mafFinal]"; exit 1; fi
if [ ! -e "${WD}/Scripts/1_PreparingData_realData.R" ]; then echo "${WD}/Scripts not found (create the link first)"; exit 1; fi
SCR=${WD}/Scripts
mkdir -p sbatch_reps log

# submit <name> <time> <mem> <cpus> <dependency job ids, colon-separated or empty> <command...>; prints the job id
submit() {
  local name=$1 time=$2 mem=$3 cpus=$4 dep=$5
  shift 5
  local f=sbatch_reps/Real_${TAG}_${name}.sh
  cat > ${f} <<EOF
#!/bin/bash
#SBATCH --job-name=Real_${TAG}_${name}
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=${cpus}
#SBATCH --mem=${mem}
#SBATCH --time=${time}
#SBATCH --output=log/%x.out
#SBATCH --error=log/%x.err

. /etc/profile.d/modules.sh
source ~/.bashrc
eval "\$(conda shell.bash hook)"
conda activate AlphaAssign_SIMplyBee

$*
EOF
  local depopt=""
  if [ -n "${dep}" ]; then depopt="--dependency=afterok:${dep}"; fi
  local id
  id=$(sbatch --parsable ${depopt} ${f}) || { echo "sbatch failed for ${name}" >&2; exit 1; }
  echo "${id}"
}

j1=$(submit 1_PreparingData   02:00:00  8GB  1 ""     Rscript ${SCR}/1_PreparingData_realData.R ${WD} ${SW} ${RAW} ${MAF}) || exit 1
jA=$(submit 2_AlphaAssign     01:00:00 16GB  1 "${j1}" Rscript ${SCR}/2_AlphaAssign_realData.R ${WD} ${SW}) || exit 1
jK=$(submit 2_KING            01:00:00 16GB  1 "${j1}" Rscript ${SCR}/2-3_KING_realData.R ${WD} ${SW}) || exit 1
jC=$(submit 2_Colony         200:00:00 16GB  1 "${j1}" Rscript ${SCR}/2-2_Colony_realData.R ${WD} ${SW}) || exit 1
jS=$(submit 2_Sequoia        100:00:00 16GB  1 "${jA}" Rscript ${SCR}/2-1_Sequoia_realData.R ${WD} ${SW}) || exit 1
j3=$(submit 3_Beagle          12:00:00 16GB  1 "${jA}" Rscript ${SCR}/3_RunBeagle_realData.R ${WD} ${SW}) || exit 1
for PED in matPed recPed noPed; do
  submit 3b_ImputationCV_${PED} 200:00:00 24GB 4 "${j3}" Rscript ${SCR}/3b_Imputation_CV_realData.R ${WD} ${SW} ${PED} 10 2026 '${SLURM_CPUS_PER_TASK}' > /dev/null || exit 1
done
j4=$(submit 4_ConvertingVCF   04:00:00 16GB  1 "${j3}" Rscript ${SCR}/4_Converting_PhasedVCF_realData.R ${WD} ${SW}) || exit 1
j5=$(submit 5_ParentAssign    12:00:00 16GB  1 "${j4}" Rscript ${SCR}/5_Haplotype_ParentAssignments_realData.R ${WD} ${SW}) || exit 1
j6=$(submit 6_MendelianSampl  12:00:00 16GB  1 "${j5}" Rscript ${SCR}/6_Checking_Gametic_MendelianSampling_Values_realData.R ${WD} ${SW}) || exit 1
j7=$(submit 7_Patrilines      24:00:00 16GB  1 "${j5}" Rscript ${SCR}/7_DeterminingPatrilines_realData.R ${WD} ${SW}) || exit 1
j8=$(submit 8_Summarise        02:00:00 16GB  1 "${j7}" Rscript ${SCR}/8_Summarise_patrilines_realData.R ${WD} ${SW}) || exit 1

echo "Submitted Real_${TAG}: step1 ${j1}; AlphaAssign ${jA}, KING ${jK}, Colony ${jC}, Sequoia ${jS}; Beagle ${j3} (+3b x3); 4 ${j4}; 5 ${j5}; 6 ${j6}; 7 ${j7}; 8 ${j8}"
