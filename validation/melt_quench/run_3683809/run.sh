#!/bin/bash -l
#SBATCH --job-name=melt_quench_Si
#SBATCH --account=djurabek
#SBATCH --partition=medium
#SBATCH --time=20:30:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=384
#SBATCH --cpus-per-task=1
#SBATCH --output=job-%j.out
#SBATCH --error=job-%j.err

# Melt-quench of the Si NEP on Roihu. Needs in.melt_quench and nep.txt (= repo Si/nep.txt) in this directory.
# Submit with: sbatch run.sh        (n=4, 512 atoms: ~1 min on 32 ranks; n=8, 4096 atoms: 256 ranks)

module load gcc/15.2.0 openmpi/5.0.10 fftw/3.3.10
export OMP_NUM_THREADS=1

srun /projappl/djurabek/fernbouv/lmp_g++_openmpi -in in.melt_quench -var n 8 -var ncool 60000000 -log log.lammps
