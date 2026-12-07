#!/bin/bash -l
#SBATCH --job-name=vasp128
#SBATCH --account=djurabek
#SBATCH --time=36:00:00
#SBATCH --partition=medium
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=384 --cpus-per-task=1
#SBATCH --output=job-%J.out
#SBATCH --error=job-%J.err
# usage: sbatch run.sh <input.xyz> <first> <last>
module load python-data
export ASE_VASP_COMMAND="srun /projappl/project_2019925/vasp-env/view/bin/vasp_std"
export VASP_PP_PATH=/scratch/project_2019925
python3 run_vasp_db_loop.py "$1" "$2" "$3"
