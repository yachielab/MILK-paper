#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkCONSTRUCT
#$ -l s_vmem=256G
#$ -l arm
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda_arm.sh

PRESUME_DIR=$1

echo "All-all matrix reconstruction from batched distances"
echo "  Directory: ${PRESUME_DIR}"

python all_all_matrix_construction.py -p $PRESUME_DIR
