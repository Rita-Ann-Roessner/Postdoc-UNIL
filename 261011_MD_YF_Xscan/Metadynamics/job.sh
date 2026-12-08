#!/bin/bash
#SBATCH --nodes 1
#SBATCH --ntasks 1
#SBATCH --cpus-per-task 8
#SBATCH --partition=l40s
#SBATCH --mem 32gb
#SBATCH --gpus=1
#SBATCH --time 24:00:00
#SBATCH --output=binder_design_%A.log
#SBATCH --mail-user=lennart.nickel@epfl.ch
#SBATCH --mail-type=ALL
#SBATCH --job-name="MD-Bindcraft"
         
# ----------------- MODULES AND ENV -----------------
module purge
module load gcc/13.2.0 openmpi/5.0.3-cuda openblas

# ----------------- SLURM CONFIG -----------------
nodes=${SLURM_NNODES:-1}
ranks=${SLURM_NTASKS:-1}
threads=${SLURM_CPUS_PER_TASK:-8}

# ----------------- GROMACS -----------------
GROMACS_ROOT=/work/scitas-share/ddossant/gromacs/2024.3/gcc-13.2.0-plumed-kuma
export PATH="${GROMACS_ROOT}/bin:${PATH}"
export LD_LIBRARY_PATH="${GROMACS_ROOT}/lib:${LD_LIBRARY_PATH:-}"

# ----------------- OPENMP -----------------
export OMP_NUM_THREADS="${threads}"
export OMP_PLACES=cores
export OMP_PROC_BIND=close

# ----------------- SYSTEM LIMITS -----------------
ulimit -c unlimited
ulimit -s unlimited

# ----------------- GROMACS PERFORMANCE HINTS -----------------
export GMX_DISABLE_GPU_TIMING=1
export GMX_GPU_DD_COMMS=1
export GMX_GPU_PME_PP_COMMS=1
export GMX_NO_QUOTES=1
export GMX_ENABLE_DIRECT_GPU_COMM=1
         
#-----------------

pwd=$(pwd)
parent_dir=$(dirname "$pwd")
grandparent_dir=$(dirname "$parent_dir")

export SUBMIT="job.sh"
START=$(date +"%s")

if [ -e production.tpr ];then
    env OMP_NUM_THREADS=$threads srun -K1 --mpi=cray_shasta -N "$nodes" -n "$ranks" -c "$threads" -m block:block --cpu-bind cores \
    gmx_mpi mdrun -deffnm production -cpi production.cpt -ntomp $threads -plumed plumed.dat -maxh 23.9
else
    # nvt
    srun -K1 --mpi=cray_shasta -N 1 -n 1 -c "$threads" -m block:block --cpu-bind cores \
    gmx_mpi grompp -f ${grandparent_dir}/nvt_SOLU.mdp -o nvt.tpr -c ${parent_dir}/minimization.gro -r ${parent_dir}/minimization.gro -p ${parent_dir}/topol.top -maxwarn 1

    env OMP_NUM_THREADS=$threads srun -K1 --mpi=cray_shasta -N "$nodes" -n "$ranks" -c "$threads" -m block:block --cpu-bind cores \
    gmx_mpi mdrun -deffnm nvt -ntomp $threads

    # npt
    srun -K1 --mpi=cray_shasta -N 1 -n 1 -c "$threads" -m block:block --cpu-bind cores \
    gmx_mpi grompp -f ${grandparent_dir}/npt_SOLU.mdp -o npt.tpr -c nvt.gro -r nvt.gro -p ${parent_dir}/topol.top -maxwarn 2

    env OMP_NUM_THREADS=$threads srun -K1 --mpi=cray_shasta -N "$nodes" -n "$ranks" -c "$threads" -m block:block --cpu-bind cores \
    gmx_mpi mdrun -deffnm npt -ntomp $threads

    # production
    srun -K1 --mpi=cray_shasta -N 1 -n 1 -c "$threads" -m block:block --cpu-bind cores \
    gmx_mpi grompp -f ${grandparent_dir}/production_SOLU.mdp -o production.tpr -c npt.gro -p ${parent_dir}/topol.top -maxwarn 2

    env OMP_NUM_THREADS=$threads srun -K1 --mpi=cray_shasta -N "$nodes" -n "$ranks" -c "$threads" -m block:block --cpu-bind cores \
    gmx_mpi mdrun -deffnm production -cpi production.cpt -ntomp $threads -plumed plumed.dat -maxh 20
fi


END=$(date +"%s")
echo "$(((END-START))) seconds ran"
echo "$(((END-START)/3600)) full hours ran"

num1=$(bc <<< "scale=4;($END - $START) / 3600")
num2=23

if (( $(echo "$num1 < $num2" |bc -l) )); then
  echo "last cycle was just $(((END-START)/60))min long and therefore finito"
  exit 3
else
  echo "cycle resubmitting"
  sbatch ${SUBMIT}
  exit 2
fi

