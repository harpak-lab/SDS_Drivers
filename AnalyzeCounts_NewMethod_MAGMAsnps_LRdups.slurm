#!/bin/bash

#SBATCH -J AnalyzeCounts       # Job name
#SBATCH -o AnalyzeCounts.o%j   # Name of stdout output file
#SBATCH -e AnalyzeCounts.e%j   # Name of stderr error file
#SBATCH -p normal             # Queue (partition) name
#SBATCH -N 22                  # Total # of nodes 
#SBATCH -n 22                  # Total # of mpi tasks
#SBATCH -t 5:00:00           # Run time (hh:mm:ss)
#SBATCH --mail-type=all       # Send email at begin and end of job
#SBATCH --mail-user=mjm8356@utexas.edu

# Any other commands must follow all #SBATCH directives...
module load launcher
module load Rstats

# Launch MPI code...
export LAUNCHER_WORKDIR=/scratch/08312/mjm8356/HumanSperm
export LAUNCHER_JOB_FILE="AnalyzeCounts_revisedMethod_MAGMAsnps_LRdups.tasks"
${LAUNCHER_DIR}/paramrun

# sbatch -A OTH24018 AnalyzeCounts_NewMethod_MAGMAsnps_LRdups.slurm
