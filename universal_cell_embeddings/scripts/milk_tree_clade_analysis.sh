#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkMTREEA
#$ -l s_vmem=128G
#$ -l arm
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda_arm.sh

ADATA_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/universal_cell_embeddings/subsamples/uce.ima_sample.euclidean.sample_1000000.coarse_cell_type_species.milk_celltype.replicate_001.h5ad
MILK_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/universal_cell_embeddings/downsampling/uce.ima_sample.euclidean.sample_1000000.coarse_cell_type_species.milk_celltype.replicate_001.euclidean.milk.out
OUTPUT_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/universal_cell_embeddings/analysis/milk_tree_clade_analysis/uce.ima_sample.euclidean.sample_1000000.coarse_cell_type_species.milk_celltype.replicate_001.clade_analysis.csv.gz

echo "ADATA file: ${ADATA_PATH}"
echo "MILK directory: ${MILK_DIR}"
echo "Output path: ${OUTPUT_PATH}"

python milk_tree_clade_analysis.py \
-a $ADATA_PATH \
-m $MILK_DIR \
-o $OUTPUT_PATH
