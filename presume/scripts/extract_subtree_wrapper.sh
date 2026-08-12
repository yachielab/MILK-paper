#!/bin/bash

# INPUT_DIR=$HOME/work/FRACTAL2_development/development/biased_subsampling/batch_rejection_sampling_comparison/samples/rejection
# for SAMPLE_DIR in $INPUT_DIR/PRESUME_sigma*_trial*
# do
#     echo $SAMPLE_DIR
#     qsub extract_subtree.sh $SAMPLE_DIR
# done

# INPUT_DIR=$HOME/work/FRACTAL2_development/development/biased_subsampling/batch_rejection_sampling_comparison/samples/random
# for SAMPLE_DIR in $INPUT_DIR/PRESUME_sigma*_trial*
# do
#     echo $SAMPLE_DIR
#     qsub extract_subtree.sh $SAMPLE_DIR
# done

INPUT_DIR=$HOME/work/FRACTAL2_development/development/biased_subsampling/batch_rejection_sampling_comparison/samples/batch_rejection
for SAMPLE_DIR in $INPUT_DIR/PRESUME_sigma*_trial*
do
    echo $SAMPLE_DIR
    qsub extract_subtree.sh $SAMPLE_DIR
done
