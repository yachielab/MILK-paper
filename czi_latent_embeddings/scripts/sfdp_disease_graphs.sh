#!/bin/bash
#$ -S /bin/bash
#$ -N bkSFDP
#$ -l s_vmem=16G
#$ -pe def_slot 8
#$ -cwd
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda.sh

ADATA_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/aggregated/czi.version_20240701.embedding_geneformer.cutoff_1000.aggregated.h5ad
TREE_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/downsampling/czi.version_20240701.embedding_geneformer.cutoff_1000.aggregated.euclidean.milk.out/tree_representation
OUTPUT_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/figs/sfdp_graphs/czi.version_20240701.embedding_geneformer.cutoff_1000.png

python sfdp_disease_graphs.py \
-t $TREE_DIR \
-a $ADATA_PATH \
-T 8 \
-o $OUTPUT_PATH
