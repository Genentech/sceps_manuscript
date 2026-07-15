#!/bin/bash
#SBATCH -n 1
#SBATCH -N 1
#SBATCH -t 0-8:00
#SBATCH --qos medium
#SBATCH --mem=64G
#SBATCH -o ./job_out/gsea_natri_cnmf.%j.out
#SBATCH -e ./job_out/gsea_natri_cnmf.%j.err
#SBATCH --mail-type=NONE

jupyter nbconvert --to notebook --execute --inplace 1_natri_cNMF_GSEA.ipynb
