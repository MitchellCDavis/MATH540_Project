# MATH540_Project

## Data Processing

Loosely based on https://doi.org/10.21769/BioProtoc.5295

### Download raw files
Access https://www.ebi.ac.uk/biostudies/ArrayExpress/studies/E-MTAB-6452#mt-E-MTAB-6452 using Globus to transfer into ./fastq/

### Quality control
```
bash trim.sh
```
Trims adapter sequences and low-quality reads (trim-galore). We can inspect the quality of the results in the multiqc report.

### Sequence alignment and counts
Run the code block below to get the reference genome used for alignment:
```
curl --output-dir ./reference_genome/ https://genome-idx.s3.amazonaws.com/hisat/grch38_genome.tar.gz
```
Extract the folder and check that it is named "grch38"

Run the code below to generate the alignment files: 
```
bash align.sh
```

Download reference annotation: 
```
curl --output-dir ./reference_genome/ -O https://ftp.ensembl.org/pub/release-116/gtf/homo_sapiens/Homo_sapiens.GRCh38.116.gtf.gz
gunzip reference_genome/Homo_sapiens.GRCh38.116.gtf.gz
```

Run the code below to generate the counts file: 
```
bash counts.sh
```

