# Selected figure inputs

Drawing entry points remain in `scripts/`; their input files remain here. Use fresh output destinations and run these commands from the `EVOmicsDB/` directory.

| Figure | Input directory | Drawing entry point | Scope |
|---|---|---|---|
| 1d | `data/figures/Figure1d/` | `scripts/draw_Figure1d.R` | Six molecular-category counts and the counting rule |
| 4g | `data/figures/Figure4g/` | `scripts/draw_Figure4g.R` | Five ID19 pathways from the saved GSEA result and running scores |
| 5 | `data/figures/Figure5/` | `scripts/draw_Figure5.R` | HSP90AA1 values, entry-level labels, ROC coordinates and summaries |
| 6d | `data/figures/Figure6d/` | `scripts/draw_Figure6d.R` | Full GO input table and its 131 displayed terms |

```sh
Rscript scripts/draw_Figure1d.R data/figures/Figure1d/counts.tsv outputs/Figure1d
Rscript scripts/draw_Figure4g.R data/figures/Figure4g/GSEA.rds outputs/Figure4g/Figure4g
Rscript scripts/draw_Figure5.R data/figures/Figure5 outputs/Figure5
Rscript scripts/draw_Figure6d.R data/figures/Figure6d/ID9_ID19_GO_full.tsv outputs/Figure6d/Figure6d
```

Figures 1d and 5 take output directories; 4g and 6d take filename prefixes. Figure 5 rejects an existing output directory. These commands redraw saved values and require the R packages/fonts described in the [reproduction guide](../../docs/REPRODUCING.md).

Figure 4g uses the ranked statistics in `GSEA.rds` and the hit positions for five displayed pathways in `gsea_running_scores.csv`. The script checks the ranked identifiers, values and enrichment curves. This redraw runs offline without the complete KEGG membership collection.

The companion archive maps panels to their source materials in `01_figures/FIGURE_MAP.tsv`. Figure 5 uses the full-precision values in `ROC_summary.tsv` for the displayed AUCs and the FPR and TPR columns of `ROC_coordinates.tsv` for plotting. Compare estimates using the numeric `apparent_auc` field at full precision. The `marker` text in the coordinate file is a rounded label for the legend.

In Figure 5a, TR identifies ID11, with three technical measurements of one pooled urine specimen per group. Panel f describes discrimination between those two pools. ID47 in panel g includes three individuals per group. AUC labels are rounded to three decimal places, with ties rounded up (ID18, 0.8725 to 0.873). Use the numeric `apparent_auc` field for calculations. The composite PDFs in the Zenodo directory `01_figures/manuscript_artwork/` match Supporting Data 2 and 3.
