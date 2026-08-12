#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkCELLADTA
#$ -l s_vmem=128G
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda.sh

DATA_DIR=/home/brett/work/FRACTAL2_development/development/biased_subsampling/demonstrations/datasets/czi_datasets/h5ads_integrated_embeddings
OUTPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/data
CELL_TYPE_MAP_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/metadata/czi.version_20240701.cell_type_map.pickle
CELL_TYPES_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/metadata/czi.version_20240701.cell_type_list.txt

CELL_TYPE=$( sed -n ${SGE_TASK_ID}p $CELL_TYPES_PATH )

# CELL_TYPE="L2/3-6 intratelencephalic projecting glutamatergic neuron"
# CELL_TYPE="neuron"
# CELL_TYPE_LABEL=$( echo $CELL_TYPE | sed 's/ /_/g' | sed 's/-/_/g' | sed 's/,//g' | sed 's/\+/_plus_/g' | sed 's/\//_forward_slash_/g' )

# OUTPUT_PATH=$OUTPUT_DIR/czi.version_20240701.${CELL_TYPE_LABEL}.h5ad
# IDS_PATH=$OUTPUT_DIR/czi.version_20240701.${CELL_TYPE_LABEL}.ids.txt.gz

echo "Cell type: ${CELL_TYPE}"

LABEL=czi.version_20240701

python extract_complete_cell_type_adata.py \
-d $DATA_DIR \
-c "$CELL_TYPE" \
-m $CELL_TYPE_MAP_PATH \
-l $LABEL \
-o $OUTPUT_DIR

# if [ ! -f "$OUTPUT_PATH" ] || [ ! -f "$IDS_PATH" ]
# then
#     python extract_cell_type_adata.py -d $DATA_DIR -c "$CELL_TYPE" -i $IDS_PATH -o $OUTPUT_PATH
# else
#     echo "Output file already exists!"
#     echo "  ${OUTPUT_PATH}"
#     echo "  ${IDS_PATH}"
#     echo "Done!"
# fi