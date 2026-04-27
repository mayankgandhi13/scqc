Tested with the [PBMC 3k dataset](https://www.10xgenomics.com/datasets/3-k-pb-ms-from-a-healthy-donor-1-standard-1-1-0) from 10x Genomics.

## Output

| File | Description |
|------|-------------|
| `data/qc_passing_pbmc.tsv` | Cells passing all QC thresholds |
| `data/doublets_flagged.tsv` | Cells flagged as potential doublets |
| `data/hist_umis.tsv` | nUMI distribution histogram |
| `data/hist_genes.tsv` | nGene distribution histogram |
| `data/qc_histograms.png` | QC summary plot |

## QC Thresholds

| Metric | Threshold |
|--------|-----------|
| Min nUMIs | 500 |
| Min nGenes | 200 |
| Max % mito | 20% |
| Doublet | median + 3 × MAD nUMIs |

## Results on PBMC 3k

![QC Summary](data/qc_histograms.png)

- Total cells: 2,700
- Passing QC: 2,699
- Doublets flagged: 235 (8.7%)
- Mean nUMIs (passing): 2,367
- Mean nGenes (passing): 847
- Mitochondrial genes detected: 13