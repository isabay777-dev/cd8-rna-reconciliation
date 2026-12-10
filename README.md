# Local replay of the GSE278692 RNA audit

This workflow checks RNA library totals and a sampled normalization calculation. The paired comparison uses **the same barcode and the same set of RNA feature names** on both sides. The normalization check uses a frozen list of 256 names; it does not run inference, and no model weights are distributed. Do not supply an antibody file. Hashing reads file bytes, but the analysis does not extract ADT values, apply protein thresholds or test predictions.

## Repository and environment

Keep `run_audit.py`, `prepare_inputs.py`, `reconcile.R`, `features.R`, `features.txt` and `manifest.json` together at the repository root. Keep the two trusted regression references at `expected/paired_by_donor.csv` and `expected/feature_summary.json`. The references are comparison targets, not inputs from which to construct measurements. Run trusted copies of the scripts on the hash-checked deposit files.

Use Python 3 with NumPy, pandas and the adapter's HDF5/sparse-matrix dependencies (h5py and SciPy), and `Rscript` on PATH with the R package `Matrix` installed. Provision dependencies **before** offline execution. For a release replay, record Python, package, R and Matrix versions and the platform. Allow memory for the sparse RNA matrices and space for private temporary files. Use a user-private, local, preferably encrypted scratch volume (`TMPDIR` on Unix; `TEMP`/`TMP` on Windows) with suitable permissions/ACLs. Do not use a shared sync folder for scratch.

## Obtain exactly three inputs

Download separately from [GEO GSE278692](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE278692). These steps are outside the runner; the runner makes no downloads.

| Direct supplementary download | Basename required in `--data-dir` | Preparation |
|---|---|---|
| [Annotated RNA container](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE278nnn/GSE278692/suppl/GSE278692_HNSCC_CD8TIL_AData.h5ad.gz) | `GSE278692_HNSCC_CD8TIL_AData.h5ad` | Gunzip **once**, before running. |
| [Metadata](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE278nnn/GSE278692/suppl/GSE278692_HNSCC_CD8TIL_metadata.csv.gz) | `GSE278692_HNSCC_CD8TIL_metadata.csv.gz` | Leave gzip-compressed. |
| [Full RNA counts](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE278nnn/GSE278692/suppl/GSE278692_HNSCC_CD8TIL_RNACounts.rds.gz) | `GSE278692_HNSCC_CD8TIL_RNACounts.rds.gz` | Leave gzip-compressed. |

For example, in a fresh private download directory containing the three `.gz` files, run `gzip -dk GSE278692_HNSCC_CD8TIL_AData.h5ad.gz` (or extract that one file with a gzip utility). Do not reserialize the H5AD, resave the CSV or recompress the RDS. The runner streams SHA-256 checks against `checked_inputs_sha256` in `manifest.json`: the H5AD digest covers **decompressed file bytes**, and the other two cover **compressed bytes**.

## Worked invocation

From the repository root, with the prepared files in `../geo-rna`:

```sh
python run_audit.py --data-dir ../geo-rna --output-dir ../audit-replay-01
```

Use a **new or empty** output directory, not the references directory. Keep the inputs, scripts and references unchanged during the run. Paths to repository assets are resolved relative to the runner, not the shell's current directory. On success the only result files are `paired_by_donor.csv` (six pseudonymous donors and `ALL`) and `feature_summary.json` (aggregate counts and sampled numerical agreement). No file is uploaded. For a repeat, use another new directory.

### What is computed and checked

1. `prepare_inputs.prepare(data_dir, work_dir)` prepares private `cells.tsv` and `genes.txt` from the H5AD RNA data and metadata. `reconcile.R` receives **four** paths: compressed full RDS, cell table, H5AD feature names, new paired CSV. Every field in the resulting donor table is compared with the trusted reference, independent of donor row order, quoting and platform line endings.
2. For `features.R`, the runner independently prepares metadata for **all** metadata rows. The barcode field has an empty first header in the source CSV; pandas calls it `Unnamed: 0`. Only that field, `patient` and `nCount_RNA` are selected. Sorting distinct patient strings and enumerating from 1 produces `D1` through `D6`; no patient mapping is exported. The private CSV has columns `barcode,donor,nCount_RNA`.
3. `features.R` takes **five** paths: compressed full RDS, full private metadata CSV, frozen `features.txt`, donor means CSV, numeric sample CSV. Its stop conditions require positive library sums, a complete nonduplicated barcode match covering the metadata, and equality of **every** full-RDS column sum to its matched recorded total. Only after R succeeds does the runner sum the observed donor cell counts, once per donor, after checking them against full metadata group sizes. This gives `full_matrix_cells`; the all-columns equality condition makes `full_matrix_matches` that same observed number. Neither number is inferred from the 11,572-row intersection or the normalization sample.
4. The means file establishes the measured feature set and group sizes. R normalizes by multiplying the selected sparse counts by a diagonal of `10000/lib` and applying `log1p`. It samples up to ten evenly spaced column positions per donor as specified in `features.R`. Python reads the R numeric CSV using the default pandas float parser and computes `np.log1p(count * 10000 / denominator)`, **multiplying before dividing**. It checks the maximum absolute difference from the serialized R values. Counts are checked exactly; the sampled maximum must be finite and at most `1e-12`, not bitwise identical across software versions. The runner compares numeric summary fields with the frozen JSON by metric name (absolute tolerance for the difference only); it rejects unrecognized reference metrics rather than filling them from expected values.
5. Barcodes, cell totals, gene intermediates, donor-feature means and sampled numeric values stay in private scratch. Only checked aggregates are copied out, with exclusive file creation. A normal completion or handled failure removes temporary files; after a machine crash, inspect and remove any abandoned private scratch before reuse. Deletion is not secure erasure.

## Reference results

These are the aggregate reference results for the three GEO files identified in the manifest.

| Analysis, in study chronology | Denominator | Expected observation |
|---|---:|---|
| Earlier full-matrix check | 12,677 full-RDS cells, six donors | 12,677 RNA sums match the recorded totals. |
| Earlier feature spot check | 60 sampled full-RDS cells | 254 of 256 frozen inputs measured; 254 × 60 = 15,240 sampled normalized values, agreeing within the numerical tolerance. |
| Follow-up paired reconciliation | 11,572 common barcodes | All match uniquely; 1,105 more cells occur only in the RDS. All 36,591 H5AD feature names match uniquely within 36,601 RDS names. |

For the paired cells, all full-RDS totals match the metadata. Compared with **unrestricted** full-RDS sums, H5AD X totals are equal in 5,644 cells and smaller in 5,928. Each deficit is 1–8 counts and equals the count sum in the ten RDS-only features **for that cell**; those features contribute 8,828 counts overall. On the **shared feature set**, the residual total difference is zero in all 11,572 cells, in every donor. This is an exact library-sum decomposition for this deposit, not evidence that every shared gene count is identical. It neither explains the exporter's choice of genes nor validates a protein threshold or a model.

## Provenance and ethics status

Li et al. (2025) report University of Pittsburgh IRB approval for their original study. NCT04080804 is the trial registration and HCC 18-139 the sponsor study identifier, not an IRB approval number. Fesneau et al. (2024) report written informed consent and Providence St. Joseph Institutional Review Board protocol 06-108 A for their original collection. This package concerns an author's secondary RNA analysis of public files. The author reports **no separate ethics determination** for that analysis. Neither original decision transfers automatically; no independent approval or exemption is asserted.


## Sources and citation

The public RNA exports come from [Fesneau et al. (2024)](https://doi.org/10.1038/s41467-024-54420-w). The original feature model used [GSE288199](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE288199), described by [Li et al. (2025)](https://doi.org/10.1016/j.ccell.2025.02.026). Use the software citation in CITATION.cff.

Copyright 2026 Issabay Yesmagambetov. The code, text and aggregate results in this package are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The underlying GEO data retain their upstream terms.

## Replaying the checked release

The end-to-end run used Python 3.9.6, NumPy 2.0.2, pandas 2.3.3, h5py 3.12.1, SciPy 1.13.1, R 4.6.1 and Matrix 1.7.5. From the repository root run `Rscript --vanilla example.R` for a small synthetic example with shuffled barcodes, a retained-gene discrepancy and a non-nested feature set. Then run the full command above on the three GEO inputs. The reference CSV reports one row for each of six pseudonymous donors plus the study total. No per-cell file is distributed.
