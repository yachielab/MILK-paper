#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkEXTRACT
#$ -l s_vmem=32G
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda.sh

SUBSAMPLES_DIR=$1
SUBSAMPLING_APPROACH=$2 # milk_celltype
MODEL=$3
CUTOFF=$4
DATA_DIR=$5
EMBEDDINGS_DIR=$6

CUTOFF_LABEL=cutoff_${CUTOFF}
CZI_LABEL=czi.version_20240701
MODEL_LABEL=embedding_${MODEL}
TYPE_ID=$(printf "cell_type_%03d" "$SGE_TASK_ID")
SUBSAMPLE_PATH=$SUBSAMPLES_DIR/${CZI_LABEL}.${MODEL_LABEL}.${TYPE_ID}.${CUTOFF_LABEL}.${SUBSAMPLING_APPROACH}.subsample.txt.gz
ADATA_PATH=$DATA_DIR/${CZI_LABEL}.${TYPE_ID}.h5ad
EMBEDDINGS_PATH=$EMBEDDINGS_DIR/${CZI_LABEL}.${TYPE_ID}.${MODEL_LABEL}.csv.gz

echo "Subsample path: ${SUBSAMPLE_PATH}"
echo "Complete ADATA path: ${ADATA_PATH}"
echo "Complete embeddings path: ${EMBEDDINGS_PATH}"

python extract_subsampled_single_cells.py \
-s $SUBSAMPLE_PATH \
-e $EMBEDDINGS_PATH \
-a $ADATA_PATH
