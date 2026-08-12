#!/bin/bash
. ~/.bashrc
. ~/.bash_profile
. ~/.bashrc.intr

#$ -S /bin/bash
#$ -N rINSTALL
#$ -l s_vmem=64G
#$ -cwd
#$ -pe def_slot 1
#$ -j y
#$ -o qsub_files

conda activate milk

PACKAGE=$1

R -q -e "install.packages(\"${PACKAGE}\", repos=\"https://cloud.r-project.org\")"

conda deactivate
