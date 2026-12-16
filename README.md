# scqc

Fast single-cell RNA-seq quality control in Rust. `scqc` reads a 10x Genomics
filtered matrix (`barcodes.tsv`, `genes.tsv`, `matrix.mtx`) and, for every cell, computes:

- **nUMIs**: total UMI count
- **nGenes**: number of genes detected
- **% mito**: share of UMIs from mitochondrial genes (`MT-` prefix)

It then filters cells against fixed QC thresholds, flags likely doublets
(cells with unusually high nUMIs) and writes histograms for plotting.

Tested with the [PBMC 3k dataset](https://www.10xgenomics.com/datasets/3-k-pb-ms-from-a-healthy-donor-1-standard-1-1-0) from 10x Genomics.

## Quick start

Needs Rust (edition 2024, so Rust 1.85 or newer). The plot step also needs Python 3 with matplotlib.

```bash
cargo run --release      # QC + doublets + histograms -> data/
python3 plot_qc.py       # plot -> data/qc_histograms.png
```

The input is read from `data/filtered_gene_bc_matrices/hg19/`.

## Run with Nextflow

The same two steps are also wrapped as a [Nextflow](https://www.nextflow.io/) pipeline
(`main.nf`), which can point at any 10x folder and keeps each run in its own output directory.

```bash
cargo build --release                                            # build the binary first
nextflow run main.nf                                             # PBMC 3k in data/
nextflow run main.nf --matrix_dir path/to/10x_folder --outdir results_mysample
```

| Parameter      | Default                                   | Description                       |
|----------------|-------------------------------------------|-----------------------------------|
| `--matrix_dir` | `data/filtered_gene_bc_matrices/hg19`     | 10x folder (uncompressed files)   |
| `--outdir`     | `results`                                 | Output directory                  |

Pipeline steps:

1. **SCQC**: runs the Rust binary (from `target/release/`) on the matrix
2. **PLOT_QC**: runs `plot_qc.py` on its output

Results land in `<outdir>/data/` (the files listed below) with the run log in `<outdir>/scqc.log`.
On PBMC 3k the Nextflow outputs are identical to the committed files in `data/`.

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
- Doublet cutoff: median 2,197 + 3 × MAD 499 = 3,694 nUMIs

## Limitations

- Thresholds and input/output paths are set in `src/main.rs`, not on the command line
- Mitochondrial genes are matched by the human `MT-` prefix (mouse genes use `mt-`)
- Input files must be uncompressed (no `.gz`)

## Project layout

```
src/main.rs        QC, doublet flagging, histograms
plot_qc.py         QC summary plot
main.nf            Nextflow pipeline
nextflow.config    Nextflow parameters
data/              PBMC 3k input and results
```
