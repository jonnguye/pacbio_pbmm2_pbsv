#!/bin/bash
#SBATCH --job-name=nf-leader
#SBATCH --output=nf-leader-%j.out
#SBATCH --error=nf-leader-%j.err
#SBATCH --partition=caseyg21        # Use a stable partition
#SBATCH --time=7-00:00:00           # Long enough to cover all worker durations
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G                  # Nextflow leader needs some RAM for big pipelines

# Load required modules (update based on Oak's environment)
module load biology
module load nextflow

# Run Nextflow
# -bg runs in background (optional here since it is a batch job)
# -resume allows you to pick up where you left off if it times out
nextflow run main.nf -resume
