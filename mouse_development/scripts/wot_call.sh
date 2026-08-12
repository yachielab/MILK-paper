#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkWOT
#$ -l s_vmem=128G
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

source /home/brett/setenv/miniconda.sh

ADATA_PATH=$1
LABEL=$( basename -s ".wot_input.h5ad" $ADATA_PATH )
INPUT_DIR=$( dirname $ADATA_PATH )
# ADATA_PATH=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/analysis/wot/mouse_development.concatenated.sample_40000.milk_celltype.no_integration.h5ad

OUTPUT_DIR=/home/brett/work/RepresentativeSubsampling/milk_development/mouse_development/analysis/wot

GROWTH_RATES_PATH=$INPUT_DIR/${LABEL}.growth_rates.txt
DAYS_PATH=$INPUT_DIR/${LABEL}.development_stages.wot.txt

TMAPS_DIR=$OUTPUT_DIR/${LABEL}.wot.out
if [ -d "$TMAPS_DIR" ]; then rm -r $TMAPS_DIR; fi
mkdir $TMAPS_DIR 

echo "Waddington-OT"
echo "  Input ADATA file:        ${ADATA_PATH}"
echo "  Development stages file: ${DAYS_PATH}"
echo "  Growth rates file:       ${GROWTH_RATES_PATH}"
echo "  Output directory:        ${TMAPS_DIR}"
echo ""

wot optimal_transport \
--matrix $ADATA_PATH \
--cell_days $DAYS_PATH \
--growth_iters 3 \
--lambda1 1 \
--lambda2 50 \
--epsilon 0.05 \
--cell_growth_rates $GROWTH_RATES_PATH \
--out $TMAPS_DIR \
--verbose