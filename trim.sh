mkdir -p trimmed_reads

for run in ERR{2276797..2276804}; do
    echo "Trimming $run"

    trim_galore \
        --paired \
        --quality 20 \
        --length 20 \
        --cores 4 \
        --fastqc \
        --output_dir trimmed_reads/ \
        "fastq/${run}_1.fastq.gz" \
        "fastq/${run}_2.fastq.gz" || { echo "Failed: $run" >&2; break; }
done

multiqc trimmed_reads