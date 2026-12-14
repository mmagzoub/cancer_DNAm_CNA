#!/bin/bash

#SBATCH --job-name=phylo_LAML # job name
#SBATCH --ntasks=1 # number of nodes to allocate per job
#SBATCH --cpus-per-task=4 # cpus (threads) per task
#SBATCH --partition=standard # partition (queue) to use
#SBATCH --mem 16000 # request 16Gb RAM per node

cd /home/mo/mmagzoub/DNAm_CNA/phylowgs_results/LAML
source /home/mo/.bashrc
conda activate phyloWGS_env

python2 /home/mo/mmagzoub/DNAm_CNA/phylowgs/multievolve.py --num-chains 4 --ssms /home/mo/mmagzoub/DNAm_CNA/phylowgs_results/LAML/ssm_data.txt --cnvs /home/mo/mmagzoub/DNAm_CNA/phylowgs_results/cnv_data_blank.txt --output-dir /home/mo/mmagzoub/DNAm_CNA/phylowgs_results/LAML --burnin-samples 50 --mcmc-samples 200