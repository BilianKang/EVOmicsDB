# EVOmicsDB

Analytical code for **EVOmicsDB: a clinically annotated computational framework for pan-cancer extracellular vesicle multi-omics analysis**.

**110 matrix entries · 7,120 sample columns** · [Zenodo analysis archive](https://doi.org/10.5281/zenodo.25485213)

This repository contains the R analysis modules, entry-specific settings, launchers, artificial example data and selected figure redraw inputs. Multiple entries can share samples. RF and SVM analyses rank exploratory candidates. Panel ROC estimates describe apparent performance within each entry.

## Quick start

Use Python 3.10+ and R with the required packages. Run these commands from the repository root.

```sh
cd EVOmicsDB
python3 scripts/verify_archive.py
python3 tests/validate_package.py
Rscript environment/check_packages.R demo
python3 scripts/run_demo.py --out outputs/demo
```

The demo runs differential analysis, a volcano plot and marker ROC on artificial log2 values. It requires a new output directory and has no biological interpretation. For package installation and registered datasets, start with [reproduction instructions](EVOmicsDB/docs/REPRODUCING.md).

## Repository guide

| Folder | Role |
|---|---|
| `R/` | 27 statistical modules and their shared helpers |
| `scripts/` | Analysis launchers, four figure redraws, recounting and integrity/resource tools |
| `config/` | Differential-analysis and miRNA-resolution settings |
| `data/` | [Entry registry and input guide](EVOmicsDB/data/README.md), artificial example and selected figure inputs |
| `resources/` | KEGG snapshot identities and author metabolite mappings. The gene-symbol table is external |
| `environment/` | Package inventory and dependency checks |
| `tests/` | Configuration, syntax and focused helper checks |
| `docs/` | Reproduction instructions, validation scope and file provenance |

## Run a registered entry

Run the entry and figure commands from the `EVOmicsDB/` directory.

```sh
python3 scripts/run_entry.py --id 19 --data-root /absolute/local_inputs --out outputs/ID19 --dry-run
python3 scripts/run_entry.py --id 19 --data-root /absolute/local_inputs --out outputs/ID19
```

Both commands require the matching external inputs. The runner validates file hashes before execution. See the [input guide](EVOmicsDB/data/README.md).

## Selected figures and complete evidence

The [figure input guide](EVOmicsDB/data/figures/README.md) maps Figure 1d, Figure 4g, Figure 5 and Figure 6d to their input files and scripts. Saved-value redraws do not recompute the underlying analyses. Exact reconstruction of all manuscript panels is not claimed.

The [Zenodo analysis archive](https://doi.org/10.5281/zenodo.25485213) includes the registry, analysis settings, differential results and workflows to reconstruct the ID6, ID9, ID19 and ID78 input matrices and grouping labels from public processed files. The [archive guide](EVOmicsDB/docs/REPRODUCING.md#companion-archive) explains how to locate results and verify that the input files and analytical settings match the analyses you run.

## Citation and reuse

See [CITATION.cff](EVOmicsDB/CITATION.cff) and cite the commit used for analysis. The authors’ code and documentation use the [MIT license](EVOmicsDB/LICENSE). Data and annotations retain their [third-party terms](EVOmicsDB/THIRD_PARTY_NOTICES.md).

[Project repository](https://github.com/BilianKang/EVOmicsDB) · [Database website](https://evomicsdb.com) · [Checks and limitations](EVOmicsDB/docs/VERIFICATION.md)
