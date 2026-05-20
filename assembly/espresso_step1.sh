#!/bin/bash
input_tsv=$1
outdir=$2
logdir=$3
reference_fasta=$4  #/path/to/b38.fa
gtf=$5 #/path/to/Homo_sapiens.GRCh38.95.gtf

##----------------------------------------
## LSF variables
##----------------------------------------
LSF_COMPUTE_GROUP="compute_group"
LSF_QUEUE="lsf-queue"

mem="96G"
threads=6

base=$(basename $input_tsv .tsv)

LSF_DOCKER_PRESERVE_ENVIRONMENT=false bsub -G $LSF_COMPUTE_GROUP -J espresso -oo ${logdir}/${base}_step1.out -eo ${logdir}/${base}_step1.err -n 8 -R"select[mem>${mem}] rusage[mem=${mem}] span[hosts=1]" -M $mem -q $LSF_QUEUE -a 'docker(sridnona/espresso:v2)' /bin/bash -c "source activate env && perl /bin/espresso/src/ESPRESSO_S.pl -L ${input_tsv} -F ${reference_fasta} -A ${gtf} -O ${outdir}/${base} -T $threads"
