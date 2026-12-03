#!/bin/bash
#SBATCH --job-name=example
#SBATCH --account=djurabek
#SBATCH --partition=medium
#SBATCH --time=10:15:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=384 --cpus-per-task=1  # The product should be 384

module load python-data

# ASE vasp environment variables
export ASE_VASP_COMMAND="srun /projappl/project_2019925/vasp-env/view/bin/vasp_std"
export VASP_PP_PATH=/scratch/project_2019925

/scratch/project_2019925/activation_of_impurities/ovito_env_roihu/bin/python3 run_vasp_db_loop.py

