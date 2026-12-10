#!/bin/bash

#SBATCH --job-name=macs
#SBATCH --array=0-33%9
#SBATCH --partition=256GBv2
#SBATCH --time=4:00:00
#SBATCH --output=/outs/macs/2026-09-28/macs_%A_%a.log
#SBATCH --mail-user=name@email.edu
#SBATCH --mail-type=ALL

# Make sure that logs directory specified above exists!
# Submit from the project directory.

# Read in sample and input info from the config file
$(awk -F"\t" -v ArrayTaskID=$SLURM_ARRAY_TASK_ID '$1==ArrayTaskID {print $2}' /outs/slurm_array_config_macs_2026-09-28.tsv)
