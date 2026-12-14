#!/bin/bash

#SBATCH --job-name=DNAm_glioma # job name
#SBATCH --ntasks=1 # number of nodes to allocate per job
#SBATCH --cpus-per-task=4 # cpus (threads) per task
#SBATCH --partition=standard # partition (queue) to use
#SBATCH --mem 4000 # request 4Gb RAM per node

/etc/profile.d/modules.sh module load R/3.6.3
srun Rscript /home/mo/mmagzoub/DNAm_CNA/R/download_met_lvl_1.R 