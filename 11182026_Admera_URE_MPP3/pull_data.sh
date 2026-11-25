#!/bin/bash

#SBATCH --job-name=basespace
#SBATCH --time=3:00:00              
#SBATCH --mem=64G                  
#SBATCH --cpus-per-task=16
#SBATCH --nodes=1
#SBATCH --ntasks=1

mkdir -p admera

bs download project -i 528703176 -o admera --extension=fastq.gz
