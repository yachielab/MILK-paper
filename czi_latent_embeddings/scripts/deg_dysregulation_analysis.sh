#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkDEG
#$ -pe def_slot 1
#$ -l s_vmem=128G 
#$ -l arm
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda_arm.sh

CELL_TYPE=$1

ADATA_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/subsamples/czi.version_20240701.embedding_geneformer.euclidean.sample_1000000.cell_type_disease.milk_celltype.replicate_001.processed_genes.h5ad
OUTPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/analysis/deg_analysis/normal_vs_disease

python deg_dysregulation_analysis.py \
-a $ADATA_PATH \
-c "$CELL_TYPE" \
-o $OUTPUT_DIR
