#!/bin/bash
. ~/.bashrc
. ~/.bash_profile
. ~/.bashrc.intr

#$ -S /bin/bash
#$ -N normENTROPY
#$ -l s_vmem=64G
#$ -cwd
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

conda activate milk

INPUT_PATH=$1
ADATA_PATH=$2
ENTROPY_PATH=$3
SEED_VAL=$4

python compute_normalized_entropy.py \
-i $INPUT_PATH \
-a $ADATA_PATH \
-e $ENTROPY_PATH \
-s $SEED_VAL

conda deactivate
