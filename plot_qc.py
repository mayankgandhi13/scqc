import matplotlib.pyplot as plt

def read_hist(path):
    bins, counts = [], []
    with open(path) as f:
        next(f)
        for line in f:
            b, c = line.strip().split('\t')
            bins.append(int(b))
            counts.append(int(c))
    return bins, counts

def read_tsv_column(path, col):
    values = []
    with open(path) as f:
        header = f.readline().strip().split('\t')
        idx = header.index(col)
        for line in f:
            values.append(float(line.strip().split('\t')[idx]))
    return values

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 5))

# --- nUMIs histogram with doublets overlaid ---
bins, counts = read_hist('data/hist_umis.tsv')
ax1.bar(bins, counts, width=180, color='steelblue', edgecolor='white', label='All cells')

doublet_umis = read_tsv_column('data/doublets_flagged.tsv', 'n_umis')
ax1.hist(doublet_umis, bins=30, color='red', alpha=0.6, label=f'Doublets (n={len(doublet_umis)})')

ax1.axvline(500, color='black', linestyle='--', label='QC threshold (500)')
ax1.axvline(min(doublet_umis), color='red', linestyle='--', label=f'Doublet threshold ({int(min(doublet_umis))})')
ax1.set_title('nUMIs per cell')
ax1.set_xlabel('nUMIs')
ax1.set_ylabel('Number of cells')
ax1.legend()

# --- nGenes histogram ---
bins, counts = read_hist('data/hist_genes.tsv')
ax2.bar(bins, counts, width=45, color='darkorange', edgecolor='white', label='All cells')

doublet_genes = read_tsv_column('data/doublets_flagged.tsv', 'n_genes')
ax2.hist(doublet_genes, bins=30, color='red', alpha=0.6, label=f'Doublets (n={len(doublet_genes)})')

ax2.axvline(200, color='black', linestyle='--', label='QC threshold (200)')
ax2.set_title('nGenes per cell')
ax2.set_xlabel('nGenes')
ax2.set_ylabel('Number of cells')
ax2.legend()

plt.suptitle('PBMC 3k QC Summary', fontsize=14, fontweight='bold')
plt.tight_layout()
plt.savefig('data/qc_histograms.png', dpi=150)
print('Saved to data/qc_histograms.png')
plt.show()