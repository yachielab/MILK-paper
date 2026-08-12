#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkRECURSE
#$ -l s_vmem=16G
#$ -l arm
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda_arm.sh

SAMPLE_PATH=$1
FASTA_PATH=$2

echo "Recursive refinement of rejection indexes"
echo "Sample path: ${SAMPLE_PATH}"
echo "Complete FASTA path: ${FASTA_PATH}"

python recursive_refinement_rejection_indexes.py \
-s $SAMPLE_PATH \
-f $FASTA_PATH \
