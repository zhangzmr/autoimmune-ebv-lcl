# Single-cell analysis for the LCL manuscript

Five scripts run the single-cell analysis used for the manuscript. Laboratory figures (Figs. 2, 3, and S2, and the PCR and immunoblot panels) are not included.

This folder is self-contained. It includes a small test dataset in `object/` and the gene lists used by the scripts in `table/`. The scripts create `plot/` and result tables when they run. Run from this directory:

```bash
cd /path/to/autoimmune-ebv-lcl
Rscript code/annotation.R
Rscript code/sample_pca.R
Rscript code/ebv_expression.R
Rscript code/host_pathways.R
Rscript code/expression_boxplots.R
```

Run `ebv_expression.R` before `host_pathways.R`. The cell-type heatmap reads the EBV test table. The other scripts can run in any order.

Or set `SLCL_ROOT` to this directory. The scripts write figures into `plot/` and result tables into `table/`.

The test objects are downsampled from the manuscript data. They keep all 24 LCLs, a few cells per sample and cluster, and the genes used by the scripts. A test run uses the same analysis idea: cell-type annotation, sample-level PCA, EBV expression, host genes and pathway scores, and sample-level boxplots. The test figures and *P* values will not match the manuscript, because the objects contain only a few cells per sample.

To run the analysis on the full data, replace the test objects with:

- `object/HCSLERA_clustered.rds` for the UMAP, marker plots, composition, lineage markers, EBV cell-type heatmap, and annotation tables.
- `object/HCSLERA_clustered_demux.rds` for sample-level PCA, boxplots, heatmaps, and pathway scores.

Gene lists in `table/`: antigen presentation, B-cell activation, leukocyte proliferation, lymphocyte proliferation, type I interferon, viral life cycle, viral process, and the autoimmune and EBV panels.

Most scripts use SingleCellExperiment, Matrix, ggplot2, dplyr, ComplexHeatmap, and circlize. The PCA script also uses edgeR, RUVSeq, and the internal packages `bioscrna` and `scgtest`. The UMAP uses `bioscrna`.

| Script | Analysis |
|---|---|
| `code/annotation.R` | Cell-type UMAP, marker dot plot, lineage markers, cluster composition, Tables S1, S2, and S5 |
| `code/sample_pca.R` | Sample-level PCA for all LCLs and for spontaneous LCLs |
| `code/ebv_expression.R` | EBV gene sample tests, latency III heatmap, EBV expression by cell type |
| `code/host_pathways.R` | Host-gene and pathway sample tests, cell-type difference heatmap |
| `code/expression_boxplots.R` | Sample-level boxplots for virus group and the 3-group autoimmune comparisons |

Expression is log2(count + 1). A sample value is the mean across cells in that LCL, or in that cell type of the LCL. A pathway score is the mean of those values across the genes in the set. Tests are two-sided Wilcoxon rank-sum tests. A heatmap asterisk is *P* < 0.05 with a higher autoimmune mean. Grey cells were not tested.
