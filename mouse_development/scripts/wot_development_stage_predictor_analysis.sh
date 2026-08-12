#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkDEVPRED
#$ -l s_vmem=128G
#$ -pe def_slot 1
#$ -t 12-27
#$ -j y
#$ -o qsub_files

TMAPS_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/analysis/wot/mouse_development.concatenated.sample_30000.author_cell_type.milk_celltype.replicate_001.wot.out/mouse_development.concatenated.sample_30000.author_cell_type.milk_celltype.replicate_001.wot.out
PAIRS_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/analysis/development_stage_change_analysis/milk_tree.development_stage_predictor_analysis.csv.gz
OUTPUT_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/analysis/development_stage_change_analysis/wot.stage_${SGE_TASK_ID}.development_stage_predictor_analysis.csv.gz

source $HOME/setenv/miniconda.sh

echo $TMAPS_DIR
echo $PAIRS_PATH
echo $SGE_TASK_ID
echo $OUTPUT_PATH

python wot_development_stage_predictor_analysis.py \
-t $TMAPS_DIR \
-p $PAIRS_PATH \
-s $SGE_TASK_ID \
-o $OUTPUT_PATH
