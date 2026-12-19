# Single-cell analysis for the LCL manuscript

Four scripts reproduce the single-cell panels. Laboratory figures (Figs. 2, 3, and S2, and the PCR and immunoblot panels) are not included.

Run from the project root, the directory that contains `object/` and `table/`:

```bash
cd /path/to/manuscript_v2
Rscript github/code/fig1.R
```

Or set `SLCL_ROOT` to that directory. The scripts write into `plot/` and `table/`. The single-cell objects are not in this folder.

Required objects:

- `object/HCSLERA_clustered.rds` for the UMAP, marker dot plot, composition plot, and EBV expression heatmap.
- `object/HCSLERA_clustered_demux.rds` for sample-level PCA, boxplots, heatmaps, and pathway scores.

Gene lists in `table/`: antigen presentation, B-cell activation, leukocyte proliferation, and lymphocyte proliferation.

Most scripts use SingleCellExperiment, Matrix, ggplot2, dplyr, ComplexHeatmap, and circlize. The PCA sections also use edgeR, RUVSeq, and the internal packages `bioscrna` and `scgtest`. The UMAP uses `bioscrna`.

| Script | Figures |
|---|---|
| `code/fig1.R` | Fig. 1B UMAP, Fig. 1C sample PCA, Fig. 1D marker dot plot, Fig. 1E boxplots |
| `code/fig4.R` | Fig. 4 latency boxplots, latency heatmap, and lytic-gene boxplots |
| `code/fig5.R` | Fig. 5A spontaneous-LCL PCA, Fig. 5B cell-type heatmap, Fig. 5C boxplots |
| `code/supplement.R` | Fig. S1B lineage markers, Fig. S1C composition, Fig. S3, Tables S1, S2, and S5 |

`fig4.R` and `fig5.R` first calculate the sample-level Wilcoxon tests, then draw the figure panels. Those calculation steps also write the intermediate plots used to choose the genes. The Fig. 5A panel in the manuscript is the RUV k = 2 PCA written by `fig5.R`.

Expression is log2(count + 1). A sample value is the mean across cells in that LCL, or in that cell type of the LCL. A pathway score is the mean of those values across the genes in the set. Tests are two-sided Wilcoxon rank-sum tests. A heatmap asterisk is *P* < 0.05 with a higher autoimmune mean. Grey cells were not tested.
