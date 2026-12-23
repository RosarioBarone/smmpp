#!/bin/bash
#SBATCH --job-name=smmpp_sim
#SBATCH --ntasks=40
#SBATCH --nodes=1
#SBATCH --output=output.txt

R CMD BATCH sim.R output.out
