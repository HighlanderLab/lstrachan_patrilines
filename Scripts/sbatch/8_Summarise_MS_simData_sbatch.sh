#!/bin/bash
#
# MS / opposing-rate summary (8_Summarise_MS_simData.R) for the 10 simulated replicates + the real data; submit once.
# Writes MS_plot.png and Opposing_rate_summary.csv into the project folder. Run after step 6 (sim and real).
#
#SBATCH --job-name=8_Summarise_MS_simData
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16GB
#SBATCH --time=02:00:00
#SBATCH --output=log/%x.out
#SBATCH --error=log/%x.err

# Initialise the environment modules
. /etc/profile.d/modules.sh
source ~/.bashrc
eval "$(conda shell.bash hook)"
conda activate AlphaAssign_SIMplyBee

# Run the program (args: nRep workingDir softwareDir)
cd /home/jo319kis/Projects/Honeybee_patriline_paper
Rscript /home/jo319kis/Projects/Honeybee_patriline_paper/Scripts/8_Summarise_MS_simData.R 10 "/home/jo319kis/Projects/Honeybee_patriline_paper" "/home/jo319kis/bin"
