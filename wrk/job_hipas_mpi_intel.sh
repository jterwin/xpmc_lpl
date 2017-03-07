#!/bin/bash

#PBS -l nodes=1:ppn=8:Y21G
#PBS -l walltime=10:00:00
#PBS -r n
#PBS -o output.txt
#PBS -j oe
#PBS -S /bin/sh

cd $PBS_O_WORKDIR
time mpirun ./xpmc.x
