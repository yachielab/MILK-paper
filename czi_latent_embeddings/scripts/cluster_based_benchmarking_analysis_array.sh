#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkBENCH
#$ -pe def_slot 1
#$ -l s_vmem=64G
#$ -l arm
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda_arm.sh

INPUT_PATHLIST=$1
INPUT_PATH=$( sed -n ${SGE_TASK_ID}p $INPUT_PATHLIST )
OUTPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/analysis/benchmarking_analysis/out
FILE_NAME=$( basename $INPUT_PATH )
OUTPUT_PATH=$OUTPUT_DIR/${FILE_NAME}

echo $INPUT_PATH
echo $OUTPUT_PATH

CELL_ONTOLOGY_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/miscellaneous/cell_type_ontology.csv.gz
TISSUE_ONTOLOGY_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/miscellaneous/tissue_ontology.csv.gz

python cluster_based_benchmarking_analysis.py \
-i $INPUT_PATH \
-c $CELL_ONTOLOGY_PATH \
-t $TISSUE_ONTOLOGY_PATH \
-o $OUTPUT_PATH
