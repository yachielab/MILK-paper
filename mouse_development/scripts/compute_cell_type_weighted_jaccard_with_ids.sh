#!/bin/bash
. ~/.bashrc
. ~/.bash_profile
. ~/.bashrc.intr

#$ -S /bin/bash
#$ -N idJACCARD
#$ -l s_vmem=60G
#$ -cwd
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

conda activate milk

DICT_PATH=$1
NODE_IDS_PATH=$2
MAPPED_ADATA_PATH=$3
GT_DIR=$4
OUTPUT_DIR=$5

echo $DICT_PATH
echo $NODE_IDS_PATH
echo $MAPPED_ADATA_PATH
echo $GT_DIR
echo $OUTPUT_DIR

python compute_cell_type_weighted_jaccard_with_ids.py \
-d $DICT_PATH \
-n $NODE_IDS_PATH \
-m $MAPPED_ADATA_PATH \
-g $GT_DIR \
-o $OUTPUT_DIR

conda deactivate
