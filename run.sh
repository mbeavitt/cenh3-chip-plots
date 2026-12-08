#!/bin/bash
# Align a paired-end CENH3 (CENP-A) ChIP-seq run and its input from NCBI SRA to any reference genome, make bigwig tracks and plot them.
#
# usage: ./run.sh <reference.fa[.gz]> <IP SRR> <input SRR> [threads]
# e.g.   ./run.sh M82_T2T_plus_organelle.fa.gz SRR32058434 SRR32058433 16
#
# Outputs in out/:
#   bam/<run>.bam                       sorted alignments (all reads kept: no MAPQ filter, no deduplication)
#   tracks/<run>.cpm.128bp.bw           coverage, 128 bp bins, CPM, reads extended to fragment length
#   tracks/<ip>.log2_vs_<input>.128bp.bw  log2(IP/input), read-count scaled, pseudocount 1
set -euo pipefail
REF=$1; IP=$2; INPUT=$3; T=${4:-16}
mkdir -p out/fastq out/bam out/tracks out/qc out/tmp

# reference index (minibwa needs a bgzipped or plain FASTA)
[ -s "$REF.mbw" ] || minibwa index -t "$T" "$REF" "$REF"

for run in "$IP" "$INPUT"; do
  [ -s out/bam/$run.bam.csi ] && continue
  # reads from NCBI SRA
  prefetch -O out/fastq "$run"
  fasterq-dump out/fastq/$run -O out/fastq -t out/tmp -e "$T" --split-files
  # trim, align, sort
  fastp -i out/fastq/${run}_1.fastq -I out/fastq/${run}_2.fastq --stdout -w 6 \
        --json out/qc/$run.fastp.json --html /dev/null 2> out/qc/$run.fastp.log \
    | minibwa map -K 20m -t "$T" "$REF" - 2> out/qc/$run.minibwa.log \
    | samtools sort -@ 4 -m 2G -T out/tmp/$run -o out/bam/$run.bam -
  samtools index -c out/bam/$run.bam
  samtools flagstat out/bam/$run.bam > out/qc/$run.flagstat
  bamCoverage -b out/bam/$run.bam -o out/tracks/$run.cpm.128bp.bw \
              --binSize 128 --normalizeUsing CPM --extendReads -p "$T"
  rm -rf out/fastq/$run out/fastq/${run}_*.fastq
done

bamCompare -b1 out/bam/$IP.bam -b2 out/bam/$INPUT.bam -o out/tracks/$IP.log2_vs_$INPUT.128bp.bw \
           --binSize 128 --operation log2 --scaleFactorsMethod readCount --pseudocount 1 --extendReads -p "$T"

python plot_chromosomes.py out/tracks/$IP.cpm.128bp.bw out/tracks/$INPUT.cpm.128bp.bw out/${IP}_chromosomes.png
echo "done: out/${IP}_chromosomes.png"
