#!/bin/bash
#$ -cwd
#$ -N bkSCENIC
#$ -l s_vmem=16G
#$ -l arm
#$ -pe def_slot 8
#$ -j y
#$ -o qsub_files

N_WORKERS=4

EXPRESSION_PATH=$1
LABEL=$( basename -s ".expression.csv" $EXPRESSION_PATH )
OUTPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/scenic/out

# SCENIC_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/czi_latent_embeddings/analysis/scenic
# FULL_LABEL=czi.version_20240701.embedding_geneformer.euclidean.sample_1000000.cell_type_disease.milk_celltype.replicate_001.threshold_050.negative_threshold_005.min_cells_cutoff_50
# EXPRESSION_PATH=$SCENIC_DIR/${FULL_LABEL}.I3896517.csv

GRN_PATH=$OUTPUT_DIR/${LABEL}.grn.tsv
REGULONS_PATH=$OUTPUT_DIR/${LABEL}.regulons.csv
AUC_PATH=$OUTPUT_DIR/${LABEL}.auc.csv

echo "GRN path: ${GRN_PATH}"
echo "Regulons path: ${REGULONS_PATH}"
echo "AUCell path: ${AUC_PATH}"

eval "$( /home/brett/envs/miniconda3_arm/bin/conda shell.bash hook )"
# conda activate /home/herbert/anaconda3/envs/pyscenic
conda activate /home/herbert/miniconda3/envs/pyscenic-arm

TFS_PATH=/home/herbert/PyProjects/rejection_sampling/database/cistarget/tf_lists/allTFs_hg38.txt

echo "'pyscenic grn' call..."
pyscenic grn $EXPRESSION_PATH $TFS_PATH -o $GRN_PATH --num_workers $N_WORKERS --seed 21

echo "'pyscenic ctx' call..."
pyscenic ctx \
    $GRN_PATH \
    /home/herbert/PyProjects/rejection_sampling/database/cistarget/hg38/refseq_r80/hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather \
    /home/herbert/PyProjects/rejection_sampling/database/cistarget/hg38/refseq_r80/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather \
    -o $REGULONS_PATH \
    --annotations_fname /home/herbert/PyProjects/rejection_sampling/database/cistarget/motif2tf/motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl \
    --expression_mtx_fname $EXPRESSION_PATH \
    --num_workers $N_WORKERS

echo "'pyscenic aucell' call..."
pyscenic aucell $EXPRESSION_PATH $REGULONS_PATH -o $AUC_PATH --num_workers $N_WORKERS --seed 21

gzip $GRN_PATH
gzip $REGULONS_PATH
gzip $AUC_PATH
gzip $EXPRESSION_PATH

echo "Done!"
