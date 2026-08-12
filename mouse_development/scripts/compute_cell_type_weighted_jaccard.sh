#!/bin/bash
. ~/.bashrc
. ~/.bash_profile
. ~/.bashrc.intr

#$ -S /bin/bash
#$ -N Jacc100k
#$ -l s_vmem=80G,ljob
#$ -cwd
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

conda activate milk

INPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/downsampling/milk_trees_atlas/mouse_development.concatenated.sample_100000.author_cell_type.milk_celltype.replicate_001.pcs.milk.out/output/
MAPPED_ADATA_PATH=/home/chae/work/milk/mouse_development/pub_data/mapped_adata/mouse_development.concatenated.sample_100000.author_cell_type.milk_celltype.replicate_001.mapped.h5ad
GT_DIR=/home/chae/work/milk/mouse_development/pub_data/
OUTPUT_DIR=/home/chae/work/milk/mouse_development/analysis/jaccard/

python compute_cell_type_weighted_jaccard.py \
-i $INPUT_DIR \
-m $MAPPED_ADATA_PATH \
-g $GT_DIR \
-o $OUTPUT_DIR

conda deactivate
