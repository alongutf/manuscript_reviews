# MATQ-seq matrices (Reviewer #5, comment 2.4)

These are the matrices behind the MATQ-seq spectra and GMP-Cor values (panels G–K) of `scripts/supplementary_figures/figure_s_platforms.pdf`.

## Format

- One CSV per growth phase, in the same format as `petri-seq_data/`: rows are cells, columns are genes, the first column holds the cell names.
- Values are raw **read** counts, not UMIs. They are not normalised or log-transformed.
- `datasets.csv` lists size, depth, sparsity and GMP-Cor. `gmp_cor_new` is recomputed from the saved file with new scrambles.

| File | Condition | Cells × genes | GMP-Cor (figure) |
|---|---|---|---|
| `EEP_early_exponential.csv` | OD 0.1 | 95 × 800 | 13.8 |
| `MEP_mid_exponential.csv` | OD 0.3 | 92 × 800 | 19.7 |
| `LEP_late_exponential.csv` | OD 1.0 | 92 × 800 | 19.0 |
| `ESP_early_stationary.csv` | OD 2.0 | 91 × 800 | 15.9 |

*Salmonella* Typhimurium SL1344, improved MATQ-seq: Homberger et al., *mBio* 2023 (GEO GSE218632).

## How the matrices were made

1. **Cells.** Cells whose number of detected features (> 5 reads) is more than 2 SD from the mean of their growth phase were removed (the authors' rule; 14 of 384).
2. **Features.** rRNA, tRNA and sRNA genes were removed.
3. **Genes.** The 800 genes with the highest mean normalised expression were kept in each growth phase, so the gene lists differ between files.

The gene detection rates in panel L use the top 2,000 genes, not these 800, and cannot be recomputed from these files.

## How GMP-Cor is computed

```python
get_eig_dist(m, norm=True, norm_method='sum', norm_sum=np.median(m.sum(axis=1)), log=True)
```

GMP-Cor is the sum of (λ − threshold) over the eigenvalues above the threshold, the mean largest eigenvalue of the scrambled matrices (1,000 scrambles in the figure).

**Set `norm_sum` to the median reads per cell.** With the default `norm_sum=1`, the normalised values are so small that log(x + 1) changes almost nothing, and the result is that of the untransformed data.

## Regenerating and validating

```
python scripts/matq_seq_export_matrices.py
```

This needs the raw counts in `data/external/MATQ_seq_GSE218632/`. It rewrites the CSVs and `datasets.csv` and checks them against the figure run.
