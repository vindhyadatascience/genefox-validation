# GeneFox Statistical Validation Against R

This repository contains the standalone R reference scripts, pinned GeneFox expected values,
provenance-recorded real public dataset slices, pinned container manifest, and structured
`validation.json` results published on `https://genefox.app/validation`.

**No GeneFox application source code is included in this repository.** Every script executes
independently in R using public CRAN/Bioconductor packages and compares R's outputs directly
against the numeric literals pinned by GeneFox's automated test suite.

## Latest Release Summary (`1.2.0`)

| Metric | Value |
| --- | --- |
| GeneFox version | `1.2.0` |
| Validated app commit | `efe9782eff42a81962cd143674b3191f067c8663` |
| Reference scripts passing | **68 / 68** |
| Pinned literals passing | **4317 / 4317** (0 failures) |
| Live R agreement suites | **115** |
| Max absolute numeric diff | `2.44340658817066e-09` |
| Max relative numeric diff | `9.145256858256749e-07` |
| Container image digest | `sha256:0dad9fe76b30f0d96ec418300b7d4c1e63f842ec4e73a4ce0b06ce4a06b2f51e` |
| Target R / Bioconductor manifest | R `4.6.2`, Bioconductor `3.24`, CRAN snapshot `2026-11-01` |

## Scope and Honest Method Boundaries

- **Differential expression**: GeneFox's default DE method is two-sided Mann-Whitney U (`wilcox.test`) with Benjamini-Hochberg FDR (`p.adjust(..., "BH")`) and Hodges-Lehmann shift; `limma-trend` (`limma::eBayes(..., trend = TRUE)`) is validated separately for the Pro DE option. Neither `DESeq2` nor `edgeR` GLM DE is claimed.
- **Preranked GSEA**: GeneFox computes the unweighted/weighted (`p = 1`) Subramanian et al. (2005) walking-sum **enrichment score (ES)**, not permutation-normalized NES or permutation p-values.
- **Kruskal-Wallis effect size (`eta2[H]`)**: GeneFox reports the unclamped `(H - k + 1) / (N - k)` formula (consistent with `rstatix <= 0.7.3`); `kruskal_effsize.R` records both the unclamped value and `rstatix >= 1.1.0`'s zero-clamped value when `H < k - 1`.
- **cBioPortal MutSig / TMB / Treatment counts**: Provider-authored cohort summaries are pass-through counts/ranks; GeneFox's sample-level TMB quartiles match R's `quantile(..., type = 7)`.

See [`docs/RValidationCoverageMatrix.md`](docs/RValidationCoverageMatrix.md) for the complete surface-by-surface coverage matrix and [`Scripts/r-reference/data/README.md`](Scripts/r-reference/data/README.md) for real public dataset provenance (`TCGA-CHOL` NCI GDC Data Release 46.0 and `NCBI GEO GSE10810` / `GPL570`).

## Reproducing Locally

1. Build the pinned R validation container (or use a pre-built image matching `env/r-validation-env.json`):

```sh
docker build -t genefox-r-tests:local env/
```

2. Run every R reference script (the repository is mounted read-only at `/work`):

```sh
Scripts/r-reference/run.sh
```

3. Re-aggregate `validation.json` and verify zero failures:

```sh
python3 Scripts/r-reference/aggregate-validation.py \
  --dir Scripts/r-reference \
  --genefox-version 1.2.0 \
  --app-commit efe9782eff42a81962cd143674b3191f067c8663 \
  --image-digest sha256:0dad9fe76b30f0d96ec418300b7d4c1e63f842ec4e73a4ce0b06ce4a06b2f51e \
  --out validation.json
```

## Directory Layout

- `env/` — standalone `Dockerfile`, `r-validation-env.json`, and `install-r-tests.R`
- `Scripts/r-reference/` — all 68 R reference scripts, `_common.R`, `run.sh`, `aggregate-validation.py`
- `Scripts/r-reference/data/` — verbatim real public dataset slices (TCGA-CHOL GDC DR 46.0, GEO GSE10810 GPL570)
- `Scripts/r-reference/pinned/` — data-only pinned GeneFox expected-value tables (zero app source)
- `releases/1.2.0/validation.json` and `validation.json` — structured validation summaries
- `docs/RValidationCoverageMatrix.md` — full user-facing analysis coverage matrix
