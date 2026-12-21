# Reproducing EVOmicsDB analyses

Run all commands from the `EVOmicsDB/` directory inside the repository.

## Environment

The Python tools use Python 3.10+ and its standard library. The reference analyses used R 4.5.2. The [package inventory](../environment/R-packages.tsv) records versions for the analytical environment. Use the dependency checks below for the packages required by each example.

The demo needs `argparse`, `digest`, `edgeR`, `limma`, `dplyr`, `ggplot2`, `ggrepel`, `pROC` and `scales`. In the R installation intended for the analysis, a starting installation is:

```r
install.packages(c("BiocManager", "argparse", "digest", "dplyr", "ggplot2", "ggrepel", "pROC", "scales"))
BiocManager::install(c("edgeR", "limma"))
```

These commands install versions available to that R/Bioconductor environment; they do not pin the historical versions. For numerical reproduction, match the recorded inventory and annotation snapshots. Consult the inventory and script requirements for analyses beyond the demo.

Figure redraws additionally use `jsonlite`, `data.table`, `patchwork`, `scales`, `png`, `ragg`, `svglite`, and `enrichplot` (Figure 4g). Some scripts use Arial and Cairo graphics; operating-system libraries and fonts may also be required. A dependency check reads the environment and does not install packages:

```sh
Rscript environment/check_packages.R demo
Rscript environment/check_packages.R figures
```

## A registered entry

`data/entries.tsv` describes 110 matrix entries. `config/differential_analysis.json` supplies the execution settings. The entry runner passes the corresponding settings to the differential-analysis script.

```sh
python3 scripts/run_entry.py --id 19 --data-root /absolute/local_inputs --out outputs/ID19 --dry-run
python3 scripts/run_entry.py --id 19 --data-root /absolute/local_inputs --out outputs/ID19
```

The dry run verifies required input identities and prints the command. It does not create the output directory. A real run writes its command, effective configuration, input hashes and output hashes to `run.json`, with R output in `run.log`. Both commands require the input files to be present.

[Input access](../data/input_access.tsv) lists retrieval routes and expected local paths. Match file sizes and SHA-256 values against [the catalogue](../data/input_assets.json). Study repositories may provide different processing levels. See the [input guide](../data/README.md) for grouping inputs and access conditions.

## Analysis modules

The 27 files in `R/` include analysis entry points and shared libraries. `search_canonical.r` reads JSON from standard input. For command-line exports from a canonical RDA, use `search_export.r`. Other analysis entry points expose `--help` when their dependencies are installed.

| Task | Main entry points |
|---|---|
| Differential analysis | `differential_analysis.r` via `scripts/run_entry.py` |
| Volcano, heatmap and PCA | `volcano_plot.r`, `heatmap.r`, `pca.r` |
| GO/KEGG ORA and GSEA | `enrichment_analysis.r`, `go_bar_plot.r`, `go_bubble_plot.r`, `kegg_bar_plot.r`, `kegg_bubble_plot.r`, `gsea.r` |
| Marker ROC, ranking and panel fitting | `roc.r`, `roc_rf.r`, `roc_svm.r`, `roc_logistic.r` |
| PPI and cross-omics | `ppi.r`, `cross_omics_trend_analysis.r`, `regulatory_network.r`, `lncrna_target_network.r`, `go_network.r`, `kegg_network.r` |
| Canonical search values | `search_export.r`, `search_canonical.r` |

Use `--utils_r R/roc_utils.R` for ROC and ranking commands. For the ID19 RDA produced by the entry command above, the group codes `case` and `control` denote Cancer and Non-cancer, respectively. Supply this mapping explicitly.

```sh
Rscript R/roc.r --input_rda outputs/ID19/ID19.rda --utils_r R/roc_utils.R \
  --group_mapping_case_label case --group_mapping_control_label control \
  --group_mapping_source config/differential_analysis.json \
  --custom_gene WNT2B TPSAB1 TPSB2 --output_png outputs/ID19/ROC.png \
  --output_csv outputs/ID19/ROC_coordinates.csv --output_summary_csv outputs/ID19/ROC_summary.csv
```

Figure 4h evaluates WNT2B, TPSAB1 and TPSB2 by name. The SVM-ranked panel comprises SERPINH1, ITGA3, FCGBP, NDUFA13 and ACADVL. The RF-ranked panel comprises CKB, SERPINH1, FCGBP, UQCRC1 and CEMIP2. Each panel was fitted by logistic regression and evaluated on the same 70 samples. The resulting AUCs describe apparent performance.

The website and its deployment services are outside the scope of this standalone distribution. Supply the external resource paths explicitly. For the joint RNA/protein GSEA in Figure 6c, `kegg_network.r` uses the full-precision rankings, a fixed seed of 123 and serial execution. Use `--gsea_audit_dir` for ranked inputs, settings and full GSEA tables.

## External annotations

Full matrices, canonical expression objects and complete miRNA/lncRNA/KEGG databases are not bundled. The expected external identities are in `data/input_assets.json`; source accessions and publication identifiers are in `data/entries.tsv`.

| Script or workflow | Explicit resource argument |
|---|---|
| `gsea.r`, `kegg_bar_plot.r`, `kegg_bubble_plot.r` | `--kegg_mapping_rda /absolute/kegg_mapping.rda` |
| miRNA `enrichment_analysis.r` | `--target_db /absolute/mirna_targets.sqlite` and `--mirna_resolution` from configuration |
| `regulatory_network.r`, `cross_omics_trend_analysis.r` | `--target_map /absolute/mirna_targets.sqlite` and `--mirna_resolution` from `config/mirna_resolution.json` for miRNA; for the applicable trend branch, `--lncrna_target_db /absolute/external_targets.sqlite` |
| `lncrna_target_network.r` | `--master_lnc_target_db /absolute/external_targets.sqlite` |
| mRNA/protein `kegg_network.r` | `--kegg_mapping_rda /absolute/kegg_mapping.rda` |
| Metabolite-containing `kegg_network.r` | `--kegg_joint_snapshot_dir resources/kegg_joint_snapshot`, `--metabolite_mapping_file resources/kegg_joint_snapshot/release_metabolite_mapping.tsv`, and applicable `--lncrna_target_db` / `--mirna_target_db` / `--mirna_resolution` |
| `ppi.r` | `--string_cache_dir /absolute/string_cache` as needed |

Each module documents its required dataset, type, threshold and output arguments in its help text. The user supplies the external data and supporting databases under the applicable source terms.

`resources/kegg_joint_snapshot/` contains the manifest, author metabolite mapping and org.Hs.eg.db version. `gene_symbols.tsv`, four reference tables (`gene_pathway.tsv`, `compound_pathway.tsv`, `compound_synonyms.tsv`, `pathways.tsv`) and six raw captures are external. Applicable upstream access/reuse conditions apply. To restore a lawfully held, version-matched local copy:

```sh
python3 scripts/restore_kegg_snapshot.py --source /absolute/authorized_snapshot
python3 scripts/restore_kegg_snapshot.py --check
```

The tool verifies the local tables against the manifest and makes no network requests. Live KEGG REST results may differ from the reference snapshot. Keep restored external tables out of public ZIPs. See `THIRD_PARTY_NOTICES.md` and the snapshot manifest for provenance and upstream links.

## Recount and redraw

Recount Figure 1d from all version-matched registered matrices; use a new output directory:

```sh
python3 scripts/recount_figure1d.py --data-root /absolute/local_inputs --out outputs/Figure1d_recount
```

Redraw selected figures from the included frozen inputs:

```sh
Rscript scripts/draw_Figure1d.R data/figures/Figure1d/counts.tsv outputs/Figure1d
Rscript scripts/draw_Figure4g.R data/figures/Figure4g/GSEA.rds outputs/Figure4g/Figure4g
Rscript scripts/draw_Figure5.R data/figures/Figure5 outputs/Figure5
Rscript scripts/draw_Figure6d.R data/figures/Figure6d/ID9_ID19_GO_full.tsv outputs/Figure6d/Figure6d
```

Figure 1d and Figure 5 take output directories; Figure 4g and Figure 6d take output filename prefixes. Figure 5 refuses an existing output directory. Run these commands once with new destinations. The plotting scripts can overwrite existing files.

| Figure | Included support and boundary |
|---|---|
| 1a–c | Registry and supporting count tables in the companion archive |
| 1d | Counts, counting rule, recount and standalone redraw. The companion archive contains the full identifier union |
| 1e | Source values in the companion archive |
| 2–3 | Database design, registry counts and interface illustrations |
| 4a–j | ID19 reconstruction, Figure 4b display data and the two five-protein panels in the companion archive |
| 4g | The ID19 object and five archived curves support a standalone redraw without full pathway memberships |
| 5 | Frozen HSP90AA1 Search values, ROC coordinates, summaries and redraw supplied |
| 6a–c | Core code and archived trend and network data |
| 6d | Full GO export and all-131-term redraw supplied |

The four redraw commands use archived values. Fonts and operating systems can affect the appearance of rendered figures. See the companion archive for panel-specific analyses.

## Companion archive

The [EVOmicsDB archive on Zenodo](https://doi.org/10.5281/zenodo.25485213) contains the registry, analysis settings, results and four reconstruction workflows. Check the SHA-256 of `EVOmicsDB.zip` against `archive_sha256` in [provenance.json](provenance.json). Paths below are relative to the extracted `EVOmicsDB/` directory. For each file with an `archive_path`, the file at that location and the repository copy share the listed digest.

| Archive location | Contents |
|---|---|
| `01_figures/FIGURE_MAP.tsv` | Panel-to-evidence map |
| `02_datasets/ENTRY_INDEX.tsv` | Entry-to-result and execution-record index |
| `03_results/` | Complete differential, GSEA, joint GO, metabolite KEGG and miRNA ORA results |
| `05_methods/` | Entry-level execution records, annotation methods and reconstruction scripts |
| `05_methods/case_input_reconstruction/` | ID6, ID9 and ID19 workflows and the four-entry runner |
| `05_methods/ID78_count_reconstruction/` | ID78 count reconstruction |

The local registry column `zenodo_differential_results` uses archive-relative paths. For the input processing of ID2, ID26 and IDs 79–81, see `04_code/Supporting Code/` in the archive and the instructions supplied with the manuscript.

## Verification and provenance

```sh
python3 scripts/verify_archive.py
python3 tests/validate_package.py
```

[provenance.json](provenance.json) identifies the files, their roles and matching archive resources. `SHA256SUMS.txt` records file identities relative to the package directory, including the repository README one level above. [Verification scope](VERIFICATION.md) describes the checks performed by these commands.
