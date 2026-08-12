#!/bin/bash
#$ -S /bin/bash
#$ -N bkBROPT
#$ -cwd
#$ -l s_vmem=2G
#$ -l arm
#$ -pe def_slot 8
#$ -j y
#$ -o qsub_files

source $HOME/setenv/miniconda_arm.sh

# SAMPLE_DIR=/home/brett/work/FRACTAL2_development/development/biased_subsampling/batch_rejection_sampling_comparison/samples/rejection/PRESUME_sigma1.2_trial2
SAMPLE_DIR=$1

SAMPLING_STRATEGY=$( basename $( dirname $SAMPLE_DIR ) )
PRESUME_LABEL=$( basename $SAMPLE_DIR )
DATA_DIR=$HOME/work/FRACTAL2_development/development/biased_subsampling/data/presume
FASTA_PATH=$DATA_DIR/${PRESUME_LABEL}/sequences.fa.gz

PROJECT_DIR=$HOME/work/FRACTAL2_development/development/biased_subsampling/multiple_instance_batch_rejection_sampling
FASTAS_DIR=$PROJECT_DIR/fastas/${SAMPLING_STRATEGY}/${PRESUME_LABEL}
NEWICKS_DIR=$PROJECT_DIR/newicks/${SAMPLING_STRATEGY}/${PRESUME_LABEL}

echo "Branch length optmization"
echo "  Sample directory:           ${SAMPLE_DIR}"
echo "  Complete FASTA file:        ${FASTA_PATH}"
echo "  Subsampled FASTA directory: ${FASTAS_DIR}"
echo "  Newicks directory:          ${NEWICKS_DIR}"

cd $NEWICKS_DIR

for SUBSAMPLE_ID_PATH in $SAMPLE_DIR/sample.*.txt.gz
# for SUBSAMPLE_ID_PATH in $SAMPLE_DIR/random_sampling_trial*.txt.gz
do
    LABEL=$( basename -s ".txt.gz" $SUBSAMPLE_ID_PATH )
    SUBSAMPLE_FASTA_PATH=$FASTAS_DIR/${LABEL}.fa
    SUBSAMPLE_NEWICK_PATH=$NEWICKS_DIR/${LABEL}.gt_subtree.nwk
    echo "  Subsample ID path: ${SUBSAMPLE_ID_PATH}"
    echo "  Subsample FASTA path: ${SUBSAMPLE_FASTA_PATH}"
    echo "  Subsample Newick path: ${SUBSAMPLE_NEWICK_PATH}"

    seqkit grep -f $SUBSAMPLE_ID_PATH $FASTA_PATH > $SUBSAMPLE_FASTA_PATH
    raxmlHPC-PTHREADS-SSE3 \
    -s $SUBSAMPLE_FASTA_PATH \
    -T 8 \
    -t $SUBSAMPLE_NEWICK_PATH \
    -m GTRGAMMA \
    -f e \
    -n $LABEL

    OPTIMIZED_NEWICK_PATH=${LABEL}.gt_subtree_bropt.nwk
    echo "Output path (optimized newick): ${OPTIMIZED_NEWICK_PATH}"
    mv RAxML_result.${LABEL} $OPTIMIZED_NEWICK_PATH
    rm RAxML_*.${LABEL} $SUBSAMPLE_FASTA_PATH
done

echo "Done!
