#!/bin/bash

#PBS -N xpmc
#PBS -l select=1:ncpus=12:mpiprocs=12
#PBS -l walltime=20:00:00
#PBS -j oe
#PBS -o output.txt
#PBS -S /bin/bash

cd $PBS_O_WORKDIR

source /etc/profile.d/module.sh
source /space/hpc-apps/profile.d/bira.sh
module load mpt
module load bira-2015a-hdf5-64

time mpiexec_mpt -np 12 ./xpmc.x