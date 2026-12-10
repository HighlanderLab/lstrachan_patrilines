#!/bin/bash
#
#SBATCH --job-name=0_CreateFounders_simData__REP_
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16GB
#SBATCH --time=01:00:00
#SBATCH --output=log/%x.out
#SBATCH --error=log/%x.err


# Initialise the environment modules
. /etc/profile.d/modules.sh
source ~/.bashrc
eval "$(conda shell.bash hook)"
conda activate AlphaAssign_SIMplyBee

#0) Creating data
Rscript /home/jo319kis/Projects/Honeybee_patriline_paper/Scripts/0_CreateFounders_simData.R _REP_ "/home/jo319kis/Projects/Honeybee_patriline_paper" "/home/jo319kis/bin"

#1) Preparing the data
Rscript /home/jo319kis/Projects/Honeybee_patriline_paper/Scripts/1_PreparingData_simData.R _REP_ "/home/jo319kis/Projects/Honeybee_patriline_paper" "/home/jo319kis/bin"


#2) AlphaAssign
eval "$(conda shell.bash hook)"
conda activate AlphaAssign3.10
Rscript /home/jo319kis/Projects/Honeybee_patriline_paper/Scripts/2_AlphaAssign_simData.R _REP_ "/home/jo319kis/Projects/Honeybee_patriline_paper" "/home/jo319kis/bin"

#2) Colony

#2) KING

#2) Sequoia
Rscript /home/jo319kis/Projects/Honeybee_patriline_paper/Scripts/2-1_Sequoia_simData.R _REP_ "/home/jo319kis/Projects/Honeybee_patriline_paper" "/home/jo319kis/bin"


