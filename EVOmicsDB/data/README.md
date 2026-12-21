# Data used by this code repository

| Path | Purpose | Used by |
|---|---|---|
| `entries.tsv` | 110-entry registry, study accessions and analysis settings | Entry runner, configuration checks and Figure 1d recount |
| `input_assets.json` | Expected identities of external matrices, metadata and annotation inputs | Entry runner and recount |
| `input_access.tsv` | Recorded website endpoint/request patterns, paired with current expected local input paths | Manual retrieval; verify against the input catalogue |
| `example/` | Artificial expression values and group labels | `scripts/run_demo.py` |
| `figures/` | Frozen inputs for four supplied redraw scripts | [Figure input guide](figures/README.md) |

Paths in `input_assets.json` and `input_access.tsv` resolve below `--data-root`. The catalogue identifies 225 distinct files across 226 declarations. ID17 and ID105 share a grouping file and have separate matrix and metadata files. Verify downloaded bytes against the SHA-256 values before analysis.

For example, the recorded matrix route uses POST to `https://evomicsdb.com/api/analysis/browse/download_datafile` with a JSON body such as `{"dataset_id":"19"}`. Its expected local filename is recorded in `input_access.tsv`. No automatic data download is performed by the launchers.

The 3,888 Cancer and 3,232 Non-cancer columns are matrix-level observations. The matrices and sample workbooks are external inputs. ID49 uses 16 Cancer and 47 Non-cancer labels. Its individual sample table is withheld from public downloads. The corresponding access record has no request URL.

The `zenodo_differential_results` column gives paths relative to an extracted companion archive. Check the registry and input identities when comparing results across archives.

ID2 uses raw miRNA counts from ten samples. Of 1,186 miRNAs, 335 pass filterByExpr before TMM normalization and voom. ID26 uses 18 Cancer and 18 Non-cancer columns from the Skyline matrix. IDs 79–81 contain RPM values despite their `_counts.txt` filenames. The model uses log2(RPM + 1).
