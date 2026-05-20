#!/bin/bash
input_tsv=$1
outdir=$2
logdir=$3
reference_fasta=$4  #/path/to/b38.fa
gtf=$5 #/path/to/Homo_sapiens.GRCh38.95.gtf

##----------------------------------------
## LSF variables to set up ahead of time
##----------------------------------------
LSF_COMPUTE_GROUP="compute_group"
LSF_QUEUE="lsf-queue"

base=$(basename $input_tsv .tsv)
mem="300G"
threads=1

LSF_DOCKER_PRESERVE_ENVIRONMENT=false bsub -G $LSF_COMPUTE_GROUP -J espresso -oo ${logdir}/${base}_step3.out -eo ${logdir}/${base}_step3.err -n ${threads} -R"select[mem>${mem}] rusage[mem=${mem}] span[hosts=1]" -M ${mem} -q $LSF_QUEUE -a 'docker(sridnona/espresso:v2)' /bin/bash -c "source activate env && perl /bin/espresso/src/ESPRESSO_Q.pl -L ${outdir}/${base}/${base}.tsv.updated -A ${gtf} -V ${outdir}/${base}/${base}_compatible_isoform.tsv -T ${threads}"
