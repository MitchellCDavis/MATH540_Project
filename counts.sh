mkdir processed_data

featureCounts \
    -T 8 \
    -p \
    --countReadPairs \
    -t exon \
    -g gene_id \
    -a reference_genome/Homo_sapiens.GRCh38.116.gtf \
    -o processed_data/all_counts.txt \
    aligned_reads/ERR{2276797..2276804}_sorted.bam