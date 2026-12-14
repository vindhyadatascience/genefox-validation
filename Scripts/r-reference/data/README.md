# Real Public Dataset Validation Slices (`RNABrowser-dq78.4`)

Each TSV in this directory is a verbatim, provenance-recorded slice of a public genomic dataset used by GeneFox's end-to-end R validation scripts and FoxCore test suite (`FoxKit/Tests/FoxCoreTests/RealDatasetEndToEndRAgreementTests.swift`).

| File | Public Dataset | Version / Provenance | Reference Script |
| --- | --- | --- | --- |
| `tcga_chol_survival_gdc_dr46.tsv` | **TCGA-CHOL** (Cholangiocarcinoma) Primary Tumor overall survival + STAR-Counts `log2(TPM + 1)` (`n = 35` patients, 18 deaths, 17 censored; genes: `TP53`, `EGFR`, `MKI67`, `ALB`) | NCI GDC API (`api.gdc.cancer.gov`), **Data Release 46.0 - August 10, 2026** (`commit 8f7c2a51ab0084b216ad1b62a3fae8b945439c53`), GENCODE v36 STAR - Counts archive SHA-256 `5c4b65c6ca092215a1773376bb4e16a98de2fb57d8c8b1499b80ba7965008731` | `../real_tcga_survival_split.R` |
| `tcga_chol_tumor_normal_gdc_dr46.tsv` | **TCGA-CHOL** Primary Tumor (`n = 35`) vs Solid Tissue Normal (`n = 9`) 10-gene panel (`ALB`, `APOB`, `CYP3A4`, `KRT19`, `EPCAM`, `MKI67`, `CDKN2A`, `TP53`, `EGFR`, `MYC`), verbatim `tpm_unstranded` | NCI GDC API (`api.gdc.cancer.gov/data`), **Data Release 46.0 - August 10, 2026** (`commit 8f7c2a51ab0084b216ad1b62a3fae8b945439c53`), 44 open GENCODE v36 STAR - Counts files archive SHA-256 `5c4b65c6ca092215a1773376bb4e16a98de2fb57d8c8b1499b80ba7965008731` | `../real_tcga_tumor_normal_de.R` |
| `gse10810_gpl570_breast_slice.tsv` | **NCBI GEO GSE10810** (Breast cancer tumor `n = 31` and control `n = 27`, total `n = 58`; Pedraza et al., PMID `20029976`), 11 probes anchored on `205225_at` (`ESR1`) | Platform **GPL570** (Affymetrix HG-U133 Plus 2.0 Array), `!Series_last_update_date: Mar 25 2019`, `GSE10810_series_matrix.txt.gz` (`Last-Modified: Sun, 04 Oct 2026 17:17:11 GMT`), SHA-256 `c9cd45151a606b921e4743604cb60a5338ff1274c07f140d387293f2500c869d` | `../real_geo_correlation_scan.R` |

## Reproducing Locally

Run all three real-dataset R validations inside the pinned R validation container from the repository root:

```sh
Scripts/r-reference/run.sh real_tcga_survival_split real_tcga_tumor_normal_de real_geo_correlation_scan
```
