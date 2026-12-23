#!/bin/bash

if [ "$#" -ne 1 ]; then
    echo "Usage: $0 <dataset>"
    exit 1
fi

# Assign the first argument to the variable 'dataset'
dataset=$1

# Directory where sbatch scripts will be created
sbatch_dir="/private/groups/ioannidislab/smeriglio/out_cleaned_codes/sbatch_files/${dataset}"

# Base name for sbatch scripts
sbatch_base="job"

# Extract unique (ancestry, pheno) pairs from the hits folder
hits_folder="/private/groups/ioannidislab/smeriglio/out_cleaned_codes/vcf_files_windows/ukbb/fine_mapping_ancestries_PCA_verbose"

declare -A pairs
for dir in $(ls $hits_folder); do
    anc=$(echo $dir | cut -d'_' -f1)
    pheno=$(echo $dir | cut -d'_' -f2)
    pairs["${anc}_${pheno}"]=1
done

# Get list of files in pheno folder
pheno_folder="/private/groups/ioannidislab/smeriglio/out_cleaned_codes/phe_files/${dataset}"

# Create the sbatch scripts directory if it doesn't exist
mkdir -p $sbatch_dir

# Variables for the command
covar_file="/private/groups/ioannidislab/smeriglio/out_cleaned_codes/covar_file/${dataset}/ukb24983_GWAS_covar_filtered_proportions.phe"
keep_file="/private/groups/ioannidislab/smeriglio/out_cleaned_codes/kcutoff_0442/kcutoff_0442.king.cutoff.in.id"

# File to save submitted job IDs
job_ids_file="/private/groups/ioannidislab/smeriglio/out_cleaned_codes/tmp/submitted_job_ids.txt"
# Clear the file to start fresh
> $job_ids_file

# Create and submit sbatch scripts
job_counter=1
for key in "${!pairs[@]}"
do
    anc=$(echo $key | cut -d'_' -f1)
    pheno=$(echo $key | cut -d'_' -f2)

    vcf_file="/private/groups/ioannidislab/smeriglio/out_cleaned_codes/vcf_files/${dataset}/ancestry_${anc}.vcf"
    current_pheno_file="$pheno_folder/${pheno}.phe"

    echo "Processing ${anc} ${pheno}"

    output_dir="/private/groups/ioannidislab/smeriglio/out_cleaned_codes/output_distributions_kcutoff_0442/${dataset}/output_ancestry_${anc}/$pheno"
    mkdir -p $output_dir
    output_file="$output_dir/output"

    command_to_run="/private/home/rsmerigl/plink2 --vcf $vcf_file --pheno $current_pheno_file --glm firth-fallback hide-covar omit-ref --ci 0.95 --adjust --covar $covar_file --covar-variance-standardize --keep $keep_file --out $output_file --covar-col-nums 2-7,9-12"

    sbatch_file="$sbatch_dir/${anc}_${pheno}_$job_counter.sh"
    echo "#!/bin/bash" > $sbatch_file
    echo "#SBATCH --partition=long" >> $sbatch_file
    echo "#SBATCH --job-name=${sbatch_base}_${anc}_${pheno}_$job_counter" >> $sbatch_file
    echo "#SBATCH --output=$sbatch_dir/${anc}_${pheno}_$job_counter.out" >> $sbatch_file
    echo "#SBATCH --error=$sbatch_dir/${anc}_${pheno}_$job_counter.err" >> $sbatch_file
    echo "#SBATCH --nodes=1" >> $sbatch_file
    echo "#SBATCH --cpus-per-task=1" >> $sbatch_file
    echo "#SBATCH --time=7-00:00:00" >> $sbatch_file
    echo "#SBATCH --mem=512G" >> $sbatch_file
    echo "$command_to_run" >> $sbatch_file

    # Submit sbatch script and capture the output
    sbatch_output=$(sbatch $sbatch_file)
    # Extract job ID
    job_id=$(echo $sbatch_output | grep -oP '(?<=Submitted batch job )\d+')
    echo "Submitted job ID: $job_id"

    # Save the job ID to the file
    echo "$job_id" >> $job_ids_file

    ((job_counter++))
done
