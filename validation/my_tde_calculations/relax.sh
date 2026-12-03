#!/bin/bash
#SBATCH --job-name=implant
#SBATCH --account=djurabek
#SBATCH --partition=test
#SBATCH --time=00:15:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=384
#SBATCH --cpus-per-task=1

module load python-data
module load gcc/15.2.0 openmpi/5.0.10 fftw/3.3.10

srun lmp_g++_openmpi -in relax.lammps
