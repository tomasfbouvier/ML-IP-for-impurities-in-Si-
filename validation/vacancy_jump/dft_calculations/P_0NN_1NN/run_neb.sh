#!/bin/bash -l
#SBATCH --job-name=neb_P
#SBATCH --account=djurabek
#SBATCH --partition=medium
#SBATCH --time=36:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=384
#SBATCH --cpus-per-task=1
#SBATCH --output=job-%J.out
#SBATCH --error=job-%J.err

# DFT CI-NEB P-vacancy 0NN -> 1NN, 5 images. Restarts from neb1.traj / neb2.traj if present.
# 3671905 died at step 11 (VASP RHOSYG error, symmetry): now ISYM = 0, old WAVECARs removed.
module load python-data
export ASE_VASP_COMMAND="srun /projappl/project_2019925/vasp-env/view/bin/vasp_std"
export VASP_PP_PATH=/scratch/project_2019925

python3 neb.py neb
