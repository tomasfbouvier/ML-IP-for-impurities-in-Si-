#!/bin/bash -l
#SBATCH --job-name=eos_aSi
#SBATCH --account=djurabek
#SBATCH --partition=medium
#SBATCH --time=06:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=384
#SBATCH --cpus-per-task=1
#SBATCH --output=job-%j.out
#SBATCH --error=job-%j.err
# a-Si qEOS (in.eos) on Roihu, one node: NEP at P = 0,1,2 GPa (96 ranks each) and SW (32 ranks each), all at once.
# Needs in.eos, setup.mod, amorphous.data, Si.sw, nep.txt (= repo Si/nep.txt) here. Expected ~1-2 h.
module load gcc/15.2.0 openmpi/5.0.10 fftw/3.3.10
export OMP_NUM_THREADS=1
LMP=/projappl/djurabek/fernbouv/lmp_g++_openmpi
for P in 0 1 2; do
  srun --exact -n 96 $LMP -in in.eos -var pot nep -var P $P -var nepfile nep.txt -log log.nep_${P}GPa -screen none &
  srun --exact -n 32 $LMP -in in.eos -var pot sw  -var P $P -log log.sw_${P}GPa -screen none &
done
wait
