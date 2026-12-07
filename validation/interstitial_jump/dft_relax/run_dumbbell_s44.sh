#!/bin/bash -l
#SBATCH --job-name=relax_db44
#SBATCH --account=djurabek
#SBATCH --partition=medium
#SBATCH --time=24:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=384
#SBATCH --cpus-per-task=1
#SBATCH --output=job-%J.out
#SBATCH --error=job-%J.err

# P dumbbell DFT relaxation, restarted from ionic step 44 of 3667629 (CG line search blew up after it),
# quasi-Newton (IBRION 1, POTIM 0.2). Full node, same layout as the NEB (215 atoms, 384 ranks, worked).
module load python-data
export ASE_VASP_COMMAND="srun /projappl/project_2019925/vasp-env/view/bin/vasp_std"
export VASP_PP_PATH=/scratch/project_2019925

python3 relax.py P_dumbbell_s44 --qn > relax_P_dumbbell_s44.log 2>&1
