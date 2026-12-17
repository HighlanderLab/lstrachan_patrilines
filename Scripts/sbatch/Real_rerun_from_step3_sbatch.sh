#!/bin/bash
# Real data: rerun steps 3-8 only (Beagle phasing -> patriline summary) as chained SLURM jobs for one working directory.
# Written 2026-12-10 for the switch of the real data to phasing WITHOUT a pedigree (3_RunBeagle_realData.R and
# 4_Converting_PhasedVCF_realData.R changed; steps 5-8 unchanged). Steps 1-2 and 3b are NOT rerun.
#
# Usage (from Scripts/sbatch):  bash Real_rerun_from_step3_sbatch.sh <workingDir> <tag> [ms]
#   workingDir  folder that holds Real_data/ and has Scripts/ inside (RealMAF03 has the link RealMAF03/Scripts -> ../Scripts)
#   tag         short name used in job and log names, e.g. Main or MAF03
#   ms          optional: also run the MS / opposing-rate summary (8_Summarise_MS_simData.R) after step 6.
#               Only for the main project folder: it reads the simulated reps and <workingDir>/Real_data.
# Examples:
#   bash Real_rerun_from_step3_sbatch.sh /home/jo319kis/Projects/Honeybee_patriline_paper Main ms
#   bash Real_rerun_from_step3_sbatch.sh /home/jo319kis/Projects/Honeybee_patriline_paper/RealMAF03 MAF03
#
# Each job starts only when the jobs it needs have finished without error (--dependency=afterok); if one fails,
# the jobs after it stay pending (DependencyNeverSatisfied): check log/Real_<tag>_<step>.err and scancel the rest.
# Dependencies:  3 -> 4 -> 5 -> 6 and 7;  7 -> 8;  6 -> MS summary (only with "ms")

WD=$1
TAG=$2
MS=${3:-}
SW=/home/jo319kis/bin

if [ -z "${WD}" ] || [ -z "${TAG}" ]; then echo "Usage: bash Real_rerun_from_step3_sbatch.sh <workingDir> <tag> [ms]"; exit 1; fi
if [ ! -e "${WD}/Scripts/3_RunBeagle_realData.R" ]; then echo "${WD}/Scripts not found (create the link first)"; exit 1; fi
if [ -n "${MS}" ] && [ "${MS}" != "ms" ]; then echo "3rd argument must be 'ms' or empty, not '${MS}'"; exit 1; fi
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

j3=$(submit 3_Beagle          02:00:00 16GB  1 ""      Rscript ${SCR}/3_RunBeagle_realData.R ${WD} ${SW}) || exit 1
j4=$(submit 4_ConvertingVCF   01:00:00 16GB  1 "${j3}" Rscript ${SCR}/4_Converting_PhasedVCF_realData.R ${WD} ${SW}) || exit 1
j5=$(submit 5_ParentAssign    04:00:00 16GB  1 "${j4}" Rscript ${SCR}/5_Haplotype_ParentAssignments_realData.R ${WD} ${SW}) || exit 1
j6=$(submit 6_MendelianSampl  02:00:00 16GB  1 "${j5}" Rscript ${SCR}/6_Checking_Gametic_MendelianSampling_Values_realData.R ${WD} ${SW}) || exit 1
j7=$(submit 7_Patrilines      02:00:00 16GB  1 "${j5}" Rscript ${SCR}/7_DeterminingPatrilines_realData.R ${WD} ${SW}) || exit 1
j8=$(submit 8_Summarise       01:00:00 16GB  1 "${j7}" Rscript ${SCR}/8_Summarise_patrilines_realData.R ${WD} ${SW}) || exit 1
msinfo=""
if [ "${MS}" = "ms" ]; then
  # args: nRep workingDir softwareDir; writes MS_plot.png and Opposing_rate_summary.csv into workingDir
  jM=$(submit 8_MS_summary    01:00:00 16GB  1 "${j6}" Rscript ${SCR}/8_Summarise_MS_simData.R 10 ${WD} ${SW}) || exit 1
  msinfo="; MS summary ${jM}"
fi

echo "Submitted Real_${TAG} (steps 3-8): 3 ${j3}; 4 ${j4}; 5 ${j5}; 6 ${j6}; 7 ${j7}; 8 ${j8}${msinfo}"
