#!/bin/bash -l
#SBATCH --job-name=seg_sw
#SBATCH --account=djurabek
#SBATCH --partition=medium
#SBATCH --time=12:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=384
#SBATCH --cpus-per-task=1
#SBATCH --output=job-%j.out
#SBATCH --error=job-%j.err
# Workflow test of in.seg: real Bi patch (eam/fs + tabgap) overlaid on SW Si; 4 undercoolings (SW Tm ~1691 K), 96 ranks each,
# 51200 atoms, ~41 Bi. Needs in.seg, pot.mod, Si.sw here and Bi/Bi-Si.{eam.fs,tabgap} under potdir (-var potdir).
module load gcc/15.2.0 openmpi/5.0.10 fftw/3.3.10
export OMP_NUM_THREADS=1
LMP=/projappl/djurabek/fernbouv/lmp_g++_openmpi
for T in 1525 1575 1625 1665; do
  srun --exact -n 96 $LMP -in in.seg -var pot sw -var X Bi -var T $T -log log.sw_${T} -screen none &
done
wait
