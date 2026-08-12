#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkSAMPLING
#$ -l s_vmem=8G
#$ -pe def_slot 4
#$ -j y
#$ -o qsub_files

INPUT_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/adatas/integrated_organ_adatas/hfca.sample_30000.milk_celltype.metacells.scvi_reference.embeddings.csv.gz
METRIC=cosine
PERCENTILE=0.1
MERGE_THRESHOLD=50000
PARTITION_SIZE=25000
CACHE_SIZE_LIMIT=10000

ENVIRONMENT_PATH=/home/brett/setenv/miniconda.sh
OUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/human_fetal_cell_atlas/work/high_resolution_downsampling/hfca.sample_30000.milk_celltype.metacells.scvi_reference.embeddings.milk.out
if [ -d "$OUT_DIR" ]
then
	rm -r $OUT_DIR
fi

source $ENVIRONMENT_PATH

milk \
-i $INPUT_PATH \
-t $PERCENTILE \
-l "hfca.sample_30000.milk_celltype.metacells.scvi_reference" \
-m $METRIC \
-c $CACHE_SIZE_LIMIT \
-p $PARTITION_SIZE \
-M $MERGE_THRESHOLD \
-T 4 \
--job-scheduler "sge" \
--job-name "bkMILK" \
--job-memory 8 \
--environment-path $ENVIRONMENT_PATH \
-o $OUT_DIR
