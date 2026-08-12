#!/bin/bash

# SAMPLE_DIR=$HOME/work/FRACTAL2_development/development/biased_subsampling/batch_rejection_sampling_comparison/samples/rejection
# DATA_DIR=$HOME/work/FRACTAL2_development/development/biased_subsampling/data/presume
# for PRESUME_DIR in $SAMPLE_DIR/PRESUME_sigma*_trial*
# do
#     echo $PRESUME_DIR
#     PRESUME_LABEL=$( basename $PRESUME_DIR )
#     FASTA_PATH=$DATA_DIR/${PRESUME_LABEL}/sequences.fa.gz
#     for SAMPLE_PATH in $SAMPLE_DIR/${PRESUME_LABEL}/*.rejection_index.txt.gz
#     do
#         echo "  $SAMPLE_PATH"
#         qsub recursive_refinement_rejection_indexes.sh $SAMPLE_PATH $FASTA_PATH
#     done
# done

SAMPLE_DIR=$HOME/work/FRACTAL2_development/development/biased_subsampling/batch_rejection_sampling_comparison/samples/batch_rejection
DATA_DIR=$HOME/work/FRACTAL2_development/development/biased_subsampling/data/presume
for PRESUME_DIR in $SAMPLE_DIR/PRESUME_sigma*_trial*
do
    echo $PRESUME_DIR
    PRESUME_LABEL=$( basename $PRESUME_DIR )
    FASTA_PATH=$DATA_DIR/${PRESUME_LABEL}/sequences.fa.gz
    for SAMPLE_PATH in $SAMPLE_DIR/${PRESUME_LABEL}/rejection_sampling.percentile*.trial*.rejection_index.txt.gz
    do
        echo "  $SAMPLE_PATH"
        qsub recursive_refinement_rejection_indexes.sh $SAMPLE_PATH $FASTA_PATH
    done
done