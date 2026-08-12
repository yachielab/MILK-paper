#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkREJECT
#$ -l s_vmem=8G
#$ -l arm
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda_arm.sh

FASTA_PATH=$1
SAMPLED_ID_PATH=$2
PARTITION=$3
OUT_DIR=$4

echo $OUT_DIR

PERCENTILE=$SGE_TASK_ID
TRIAL=$( basename -s ".txt.gz" $SAMPLED_ID_PATH | cut -d "_" -f 3 | sed 's/trial//g' )
SEED=${PERCENTILE}${TRIAL}
LABEL=rejection_sampling.${PARTITION}.percentile${PERCENTILE}.trial${TRIAL}

PRESUME_LABEL=$( basename $( dirname $SAMPLED_ID_PATH ) )

SAMPLED_FASTA_PATH=$( echo $SAMPLED_ID_PATH | sed 's/\.txt\.gz/\.fa\.gz/g' )
if [ ! -s "$SAMPLED_FASTA_PATH" ]
then
    seqkit grep -f $SAMPLED_ID_PATH $FASTA_PATH | gzip > $SAMPLED_FASTA_PATH
fi

OUTPUT_PATH=$OUT_DIR/${LABEL}.rejection_index.txt.gz

echo "Rejection sampling"
echo "Complete FASTA path: ${FASTA_PATH}"
echo "Partition: ${PARTITION}"
echo "Sample ID path: ${SAMPLED_ID_PATH}"
echo "Sample FASTA path: ${SAMPLED_FASTA_PATH}"
echo "Percentile: ${PERCENTILE}"
echo "PRESUME simulation: ${PRESUME_LABEL}"
echo "Output path: ${OUTPUT_PATH}"

if [ -s "$OUTPUT_PATH" ]
then
    echo " Output already exists! (exiting)"
    exit
fi

julia rejection_sampling.jl \
-f $FASTA_PATH \
-s $SAMPLED_FASTA_PATH \
-p $PERCENTILE \
-r $SEED \
-o $OUTPUT_PATH

echo "Done!"
