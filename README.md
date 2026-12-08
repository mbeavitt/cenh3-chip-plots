# CENH3 ChIP-seq on the M82 tomato genome

A minimal pipeline to align a CENH3 ChIP-seq run and its input to a reference genome and plot the signal along each chromosome.

It was used to place the public Heinz 1706 CENH3 ChIP-seq from Shi et al. 2026 (*Nature Genetics*, [PRJNA1201608](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1201608)) on the M82 T2T assembly from the same study ([PRJCA030093](https://ngdc.cncb.ac.cn/bioproject/browse/PRJCA030093)), with the chloroplast and mitochondrion added:

| Run | Sample |
|---|---|
| SRR32058434 | Heinz 1706 CENH3 IP |
| SRR32058433 | Heinz 1706 input |

## Steps

1. Download the reads from NCBI SRA (`prefetch`, `fasterq-dump`).
2. Trim with `fastp`, align with `minibwa`, sort with `samtools`. All reads are kept: no MAPQ filter and no deduplication, so repetitive centromeres are not blanked out.
3. Coverage with deepTools `bamCoverage`: 128 bp bins, CPM, reads extended to fragment length.
4. log2(IP/input) with deepTools `bamCompare`.
5. One plot panel per chromosome with `plot_chromosomes.py`.

## Usage

```bash
conda env create -f environment.yml
conda activate cenh3-chip
./run.sh M82_T2T_plus_organelle.fa.gz SRR32058434 SRR32058433 16
```

For IP and input CPM instead of the ratio:

```bash
python plot_chromosomes.py out/tracks/SRR32058434.cpm.128bp.bw out/tracks/SRR32058433.cpm.128bp.bw raw.png --raw
```

## Caveat

This is Heinz 1706 ChIP aligned to M82, a different cultivar. It shows where Heinz centromeres fall on M82 sequence, which is close to but not necessarily the same as M82's own centromeres; tomato centromeres can move between cultivars.
