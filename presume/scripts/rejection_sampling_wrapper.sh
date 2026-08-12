#!/bin/bash

# DATA_DIR=$HOME/work/FRACTAL2_development/development/biased_subsampling/data/presume
# SAMPLE_DIR=$HOME/work/FRACTAL2_development/development/biased_subsampling/batch_rejection_sampling_comparison/samples/random
# for PRESUME_DIR in $DATA_DIR/PRESUME_sigma*_trial*
# do
#     echo $PRESUME_DIR
#     PRESUME_LABEL=$( basename $PRESUME_DIR )
#     OUT_DIR=$HOME/work/FRACTAL2_development/development/biased_subsampling/batch_rejection_sampling_comparison/samples/rejection/${PRESUME_LABEL}
#     FASTA_PATH=$PRESUME_DIR/sequences.fa.gz
#     for SAMPLED_ID_PATH in $SAMPLE_DIR/${PRESUME_LABEL}/random_sampling_trial*.txt.gz
#     do
#         PARTITION=part_000
#         qsub -t 1:10 -tc 1 rejection_sampling.sh $FASTA_PATH $SAMPLED_ID_PATH $PARTITION $OUT_DIR
#     done  
# done

DATA_DIR=$HOME/work/FRACTAL2_development/development/biased_subsampling/data/presume
SAMPLE_DIR=$HOME/work/FRACTAL2_development/development/biased_subsampling/batch_rejection_sampling_comparison/samples/random
for PRESUME_DIR in $DATA_DIR/PRESUME_sigma*_trial*
do
    echo $PRESUME_DIR
    PRESUME_LABEL=$( basename $PRESUME_DIR )
    OUT_DIR=/home/brett/work/FRACTAL2_development/development/biased_subsampling/batch_rejection_sampling_comparison/samples/batch_rejection/${PRESUME_LABEL}
    for FASTA_PATH in $PRESUME_DIR/partitioned_fastas/sequences.part_*.fa.gz
    do
        PARTITION=$( basename $FASTA_PATH | cut -d "." -f 2 )
        echo "  ${FASTA_PATH}"
        for SAMPLED_ID_PATH in $SAMPLE_DIR/${PRESUME_LABEL}/random_sampling_trial*.txt.gz
        do
            echo "    ${SAMPLED_ID_PATH}"
            qsub -t 1:10 -tc 1 rejection_sampling.sh $FASTA_PATH $SAMPLED_ID_PATH $PARTITION $OUT_DIR
        done  
    done
done

