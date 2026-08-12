#!/bin/bash
#$ -S /bin/bash
#$ -N bkSFDP
#$ -l s_vmem=16G
#$ -pe def_slot 8
#$ -cwd
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda.sh

MILK_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/downsampling/regulon_score_milk_trees/hfca.sample_30000.milk_celltype.replicate_001.metacell.subsample_dataset.regulon_scores.input.milk.out
METADATA_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/analysis/regulon_activity_scores/global_matrices/hfca.sample_30000.milk_celltype.replicate_001.metacell.subsample_dataset.regulon_scores.metadata.csv.gz
OUTPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/graphs/sfdp_graphs

LABEL=$( basename -s ".input.milk.out" $MILK_DIR )
OUTPUT_PATH=$OUTPUT_DIR/${LABEL}.sfdp_layout.pbz2

echo $MILK_DIR
echo $METADATA_PATH
echo $OUTPUT_PATH

python sfdp_graph_visualization_matplotlib_regulon_scores.py \
-m $MILK_DIR \
-a $METADATA_PATH \
-T 8 \
-o $OUTPUT_PATH
