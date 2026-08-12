#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkIG
#$ -l s_vmem=64G
#$ -l arm
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda_arm.sh

MILK_DIR=$1
SUBSAMPLE_PATH=$2
METADATA_LABEL=$3
OUTPUT_PATH=$4
METADATA_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/metadata/czi.version_20240701.biological_features.csv.gz
CELL_ONTOLOGY_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/miscellaneous/cell_type_ontology.csv.gz
TISSUE_ONTOLOGY_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/miscellaneous/tissue_ontology.csv.gz


echo "MILK directory: ${MILK_DIR}"
echo "Metadata label: ${METADATA_LABEL}"
echo "Subsample file: ${SUBSAMPLE_PATH}"
echo "Output path:    ${OUTPUT_PATH}"

python milk_tree_information_gain_analysis_all_variables.py \
-m $MILK_DIR \
-M $METADATA_LABEL \
-s $SUBSAMPLE_PATH \
-c $CELL_ONTOLOGY_PATH \
-t $TISSUE_ONTOLOGY_PATH \
-o $OUTPUT_PATH
