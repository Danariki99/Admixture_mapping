#!/bin/bash
#SBATCH --job-name=hla_table_s4
#SBATCH --output=./hla_table_s4.out
#SBATCH --error=./hla_table_s4.err
#SBATCH --partition=long
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=04:00:00

source /private/home/rsmerigl/anaconda3/bin/activate gnomix

cd /private/home/rsmerigl/codes/cleaned_codes/Admixture_paper_folder/Admixture_mapping/post_analysis

python -u hla_region_ancestry_counts.py && python -u hla_global_comparison_table.py
