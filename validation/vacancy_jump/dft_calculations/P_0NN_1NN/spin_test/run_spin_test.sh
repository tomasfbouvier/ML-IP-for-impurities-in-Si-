#!/bin/bash -l
#SBATCH --job-name=spin_P
#SBATCH --account=djurabek
#SBATCH --partition=medium
#SBATCH --time=10:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=384
#SBATCH --cpus-per-task=1
#SBATCH --output=job-%J.out
#SBATCH --error=job-%J.err

# Spin-polarisation test of the P 0NN->1NN DFT barrier: 3 single points on the converged band (spin_test.py).
module load python-data
export ASE_VASP_COMMAND="srun /projappl/project_2019925/vasp-env/view/bin/vasp_std"
export VASP_PP_PATH=/scratch/project_2019925

python3 spin_test.py
