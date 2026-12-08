# CENH3 ChIP-seq alignment and chromosome plots

A minimal pipeline to align a paired-end CENH3 (CENP-A) ChIP-seq run and its input from NCBI SRA to any reference genome, and plot the signal along each chromosome.

## Steps

1. Download the reads from NCBI SRA (`prefetch`, `fasterq-dump`).
2. Trim with `fastp`, align with `minibwa`, sort with `samtools`. All reads are kept: no MAPQ filter and no deduplication, so repetitive centromeres are not blanked out.
3. Coverage with deepTools `bamCoverage`: 128 bp bins, CPM, reads extended to fragment length.
4. log2(IP/input) with deepTools `bamCompare`.
5. One plot panel per chromosome with `plot_chromosomes.py` (sequences shorter than 10% of the longest, such as organelles and unplaced contigs, are left out).

## Usage

```bash
conda env create -f environment.yml
conda activate cenh3-chip
./run.sh <reference.fa[.gz]> <IP SRR> <input SRR> [threads]
```

For IP and input CPM instead of the ratio:

```bash
python plot_chromosomes.py out/tracks/<IP>.cpm.128bp.bw out/tracks/<input>.cpm.128bp.bw raw.png --raw
```

## Example

Public Heinz 1706 tomato CENH3 ChIP-seq from Shi et al. 2026 (*Nature Genetics*, [PRJNA1201608](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1201608)) on the M82 T2T assembly from the same study ([PRJCA030093](https://ngdc.cncb.ac.cn/bioproject/browse/PRJCA030093)), with the chloroplast and mitochondrion added:

```bash
./run.sh M82_T2T_plus_organelle.fa.gz SRR32058434 SRR32058433 16
```

![CENH3 IP / input along each M82 chromosome](docs/example_M82_Heinz1706.png)

Heinz 1706 and M82 are different cultivars, so this shows where Heinz centromeres fall on M82 sequence, not necessarily M82's own centromeres.
