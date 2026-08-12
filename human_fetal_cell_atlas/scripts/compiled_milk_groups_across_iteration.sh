#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N bkCOMPILED
#$ -pe def_slot 1
#$ -l s_vmem=64G
#$ -j y
#$ -o qsub_files

MILK_DIR=$1

source /home/brett/setenv/miniconda.sh

python compiled_milk_groups_across_iteration.py -m $MILK_DIR