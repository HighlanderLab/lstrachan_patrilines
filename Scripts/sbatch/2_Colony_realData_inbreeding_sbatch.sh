#!/bin/bash
#
#SBATCH --job-name=2_Colony_realData_inbreeding
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16GB
#SBATCH --time=200:00:00
#SBATCH --output=log/%x.out
#SBATCH --error=log/%x.err


# Initialise the environment modules
. /etc/profile.d/modules.sh
source ~/.bashrc
eval "$(conda shell.bash hook)"
conda activate AlphaAssign_SIMplyBee


# Run the program
export OMP_NUM_THREADS=4
Rscript /home/jo319kis/Projects/Honeybee_patriline_paper/Scripts/2-2_Colony_realData_inbreeding.R "/home/jo319kis/Projects/Honeybee_patriline_paper" "/home/jo319kis/bin"
