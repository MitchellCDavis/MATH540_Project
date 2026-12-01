set -o pipefail

mkdir -p aligned_reads alignment_logs

for run in ERR{2276797..2276804}; do
    echo "Aligning $run"

    hisat2 \
        -p 6 \
        -x grch38/genome \
        -1 trimmed_reads/${run}_1_val_1.fq.gz \
        -2 trimmed_reads/${run}_2_val_2.fq.gz \
        2> alignment_logs/${run}_alignment.log \
        | samtools sort -@ 3 -o aligned_reads/${run}_sorted.bam - \
        || exit 1

    samtools index aligned_reads/${run}_sorted.bam || exit 1

    echo "Completed $run"
done