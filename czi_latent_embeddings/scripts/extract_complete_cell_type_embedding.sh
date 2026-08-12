#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkCELLEMB
#$ -l s_vmem=32G
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda.sh

MODEL=$1

RAW_DIR=/home/brett/work/FRACTAL2_development/development/biased_subsampling/demonstrations/datasets/czi_datasets/h5ads_integrated_embeddings
DATA_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/data
OUTPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/data/embeddings
CELL_TYPE_MAP_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/metadata/czi.version_20240701.cell_type_map.pickle
CELL_TYPES_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/metadata/czi.version_20240701.cell_type_list.txt

CELL_TYPE=$( sed -n ${SGE_TASK_ID}p $CELL_TYPES_PATH )

echo "Cell type: ${CELL_TYPE}"

LABEL=czi.version_20240701

python extract_complete_cell_type_embedding.py \
-d $DATA_DIR \
-c "$CELL_TYPE" \
-m $CELL_TYPE_MAP_PATH \
-r $RAW_DIR \
-l $LABEL \
-M $MODEL \
-o $OUTPUT_DIR
