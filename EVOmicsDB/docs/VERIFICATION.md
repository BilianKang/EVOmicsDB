# Verification and scope

Run the following checks from the `EVOmicsDB/` directory.

```sh
python3 scripts/verify_archive.py
python3 tests/validate_package.py
Rscript environment/check_packages.R demo
Rscript environment/check_packages.R figures
python3 scripts/run_demo.py --out outputs/new_demo
```

| Check | Scope |
|---|---|
| Package integrity | SHA-256 of the repository README and each listed package file except the checksum list itself |
| Registry | 110 unique entries, 7,120 sample columns, configuration consistency, 226 external input records and 220 access records |
| Analysis contracts | Python and R syntax, identifier namespaces, regulator resolution, GO classification and external KEGG restoration on synthetic inputs |
| Figure inputs | Six molecular categories and their aggregate counts for Figure 1d |
| Synthetic example | Differential analysis, volcano plot and marker ROC on artificial values |

The package validator accepts `--rscript /absolute/path/to/Rscript`. It runs without study datasets or network downloads. Use a fresh directory for each example.

To check a registered analysis, follow [the entry instructions](REPRODUCING.md#a-registered-entry). The runner verifies the input hashes and records the effective settings. Compare the resulting full and significant CSVs against the matching entry in a companion archive with the same input identities and settings. The [four redraw commands](../data/figures/README.md) use the supplied plotting inputs. Apparent ROC performance within a study requires independent validation before clinical interpretation.
