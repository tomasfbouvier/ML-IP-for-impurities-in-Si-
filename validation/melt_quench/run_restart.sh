#!/bin/bash -l
#SBATCH --job-name=mq_restart
#SBATCH --account=djurabek
#SBATCH --partition=medium
#SBATCH --time=01:00:00
#SBATCH --nodes=2
#SBATCH --ntasks-per-node=384
#SBATCH --cpus-per-task=1
#SBATCH --output=job-%j.out
#SBATCH --error=job-%j.err

# Restartable melt-quench (in.mq_restart). Starts fresh if there is no restart.* file, otherwise continues from the
# newest one. Chain jobs:  j=$(sbatch --parsable run_restart.sh); sbatch --dependency=afterany:$j run_restart.sh
NCOOL=3000000      # cooling steps 3000 K -> 1 K (0.5 fs), must be the same in every job of the chain
N=8                # cells per side (8: 4096 atoms)

module load gcc/15.2.0 openmpi/5.0.10 fftw/3.3.10
export OMP_NUM_THREADS=1

R=$(ls restart.* 2>/dev/null | sort -t. -k2 -n | tail -1)
[ -z "$R" ] && R=none
D=none; DSTEP=0
if [ "$R" = none ]; then   # continue an in.melt_quench run (no restart file yet) from a frame of its traj.dump
  D=$(ls start_*.dump 2>/dev/null | tail -1)           # start frame saved by an earlier job of this chain
  if [ -z "$D" ] && [ -f traj.dump ]; then             # first time: last complete frame of traj.dump
    DSTEP=$(awk '/ITEM: TIMESTEP/{getline; s=$1; next} /ITEM: NUMBER OF ATOMS/{getline; N=$1; next}
                 /ITEM: ATOMS/{c=0; cur=s; next} {c++; if (c==N) last=cur} END{print last}' traj.dump)
    D=start_$DSTEP.dump
    awk -v d=$DSTEP '/ITEM: TIMESTEP/{getline t; p=(t==d); if (p) print; if (p) print t; next} p' traj.dump > $D
  fi
  [ -z "$D" ] && D=none
  if [ "$D" != none ]; then
    DSTEP=${D#start_}; DSTEP=${DSTEP%.dump}
    # LAMMPS writes the DSTEP frame again and appends from there: drop DSTEP onwards (incl. a half-written frame)
    awk -v d=$DSTEP '/ITEM: TIMESTEP/{getline t; if (t>=d) exit; print; print t; next} 1' traj.dump > traj.dump.tmp &&
      mv traj.dump.tmp traj.dump
  fi
fi
echo "continuing from: restart $R, dump $D step $DSTEP"
srun /projappl/djurabek/fernbouv/lmp_g++_openmpi -in in.mq_restart -var restart $R -var dump $D -var dstep $DSTEP \
     -var n $N -var ncool $NCOOL \
     -var tlimit 00:55:00 -log log.$SLURM_JOB_ID
