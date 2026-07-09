#!/bin/bash
#SBATCH --job-name=tcga_analysis
#SBATCH --output=tcga_analysis_%j.out
#SBATCH --error=tcga_analysis_%j.err
#SBATCH --time=08:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --partition=cv2

# Activate the environment (adjust the path to your conda/micromamba if needed)
#source /public/home/maji_gibh/miniconda3/etc/profile.d/conda.sh
#conda activate tcga_analysis

# Go to the working directory
cd /public/home/maji_gibh/global_hypo_project/TE_results_clean/tcga_analysis

# Run the analysis
Rscript /public/home/maji_gibh/global_hypo_project/TE_results_clean/tcga_analysis/tcga_final_combined_figure.R
