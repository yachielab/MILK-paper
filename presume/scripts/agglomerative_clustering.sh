#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkCLUST
#$ -l s_vmem=256G
#$ -l arm
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda_arm.sh

DISTANCE_MATRIX_PATH=$1

python agglomerative_clustering.py -d $DISTANCE_MATRIX_PATH
