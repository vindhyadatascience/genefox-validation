# Pinned R validation environment for the r-tests container image.
# All CRAN binaries come from one dated Posit Package Manager snapshot; Bioconductor is pinned to
# one explicit release; sensitive statistical reference packages are verified by source tarball
# SHA-256 and exact version; and an installed-package lock manifest is written into the image.
# The single source of truth for these pins is r-validation-env.json.

CRAN_SNAPSHOT_DATE <- "2026-11-01"
BIOC_VERSION <- "3.24"

snapshot <- sprintf(
    "https://packagemanager.posit.co/cran/%s/bin/linux/noble-%s/%s",
    CRAN_SNAPSHOT_DATE,
    R.version[["arch"]],
    substr(as.character(getRversion()), 1, 3)
)
options(repos = c(CRAN = snapshot))

install_pinned_source <- function(pkg, expected_version, expected_sha256, urls, filename) {
    dest <- file.path(tempdir(), filename)
    downloaded <- FALSE
    for (u in urls) {
        if (!inherits(try(download.file(u, dest, mode = "wb", quiet = TRUE), silent = TRUE), "try-error")) {
            downloaded <- TRUE
            break
        }
    }
    stopifnot(downloaded)
    stopifnot(identical(unname(tools::sha256sum(dest)), expected_sha256))
    install.packages(dest, repos = NULL, type = "source")
    stopifnot(as.character(packageVersion(pkg)) == expected_version)
}

cran <- c("survival", "ggplot2", "FSA", "rstatix", "BiocManager", "circlize", "scales", "jsonlite", "scrutiny")
install.packages(cran, repos = snapshot)

# The Dunn agreement checks are pinned to dunn.test 1.4.1; 1.4.2 fails
# multiple_comparisons_adjustment (PSort[1, i]: incorrect number of dimensions) and changes Z.
install_pinned_source(
    pkg = "dunn.test",
    expected_version = "1.4.1",
    expected_sha256 = "e643d844dd89a466effa603748d88a505daba4a75c405240282227bc9c880f0c",
    urls = c("https://cran.r-project.org/src/contrib/Archive/dunn.test/dunn.test_1.4.1.tar.gz"),
    filename = "dunn.test_1.4.1.tar.gz"
)

# drc is pinned from the CRAN tarball with a checked SHA-256; its dependencies come from the dated snapshot.
install.packages(c("MASS", "car", "gtools", "multcomp", "plotrix", "sandwich", "scales"), repos = snapshot)
install_pinned_source(
    pkg = "drc",
    expected_version = "4.0.0",
    expected_sha256 = "4fec25ca2d44dbb69259051a18c7323def632976e78998eb950f1e93c23a552b",
    urls = c(
        "https://cran.r-project.org/src/contrib/drc_4.0-0.tar.gz",
        "https://cran.r-project.org/src/contrib/Archive/drc/drc_4.0-0.tar.gz"
    ),
    filename = "drc_4.0-0.tar.gz"
)

# limma and edgeR are pinned from the Bioconductor 3.24 source tarballs with checked SHA-256s and
# installed BEFORE ComplexHeatmap so BiocManager (update = FALSE) keeps these exact versions.
install.packages("statmod", repos = snapshot)
install_pinned_source(
    pkg = "limma",
    expected_version = "4.0.0",
    expected_sha256 = "812833d1b99f313700d585ba99b5d430a5ef909d80c5e861ae9365cd7a7a7ab4",
    urls = c(
        sprintf("https://bioconductor.org/packages/%s/bioc/src/contrib/limma_4.0.0.tar.gz", BIOC_VERSION),
        sprintf("https://bioconductor.org/packages/%s/bioc/src/contrib/Archive/limma/limma_4.0.0.tar.gz", BIOC_VERSION)
    ),
    filename = "limma_4.0.0.tar.gz"
)

install_pinned_source(
    pkg = "edgeR",
    expected_version = "5.0.0",
    expected_sha256 = "ffe30855accea535294b5533be978ec139c067a81f12cec83f8cec3aab30aa92",
    urls = c(
        sprintf("https://bioconductor.org/packages/%s/bioc/src/contrib/edgeR_5.0.0.tar.gz", BIOC_VERSION),
        sprintf("https://bioconductor.org/packages/%s/bioc/src/contrib/Archive/edgeR/edgeR_5.0.0.tar.gz", BIOC_VERSION)
    ),
    filename = "edgeR_5.0.0.tar.gz"
)

BiocManager::install("ComplexHeatmap", version = BIOC_VERSION, ask = FALSE, update = FALSE)
stopifnot(as.character(BiocManager::version()) == BIOC_VERSION)
stopifnot(as.character(packageVersion("limma")) == "4.0.0", as.character(packageVersion("edgeR")) == "5.0.0")

# synergyfinder is pinned from the Bioconductor 3.24 source tarball with a checked SHA-256; its CRAN
# imports come from the dated snapshot while drc stays at 4.0-0.
install.packages(c("reshape2", "tidyverse", "furrr", "ggforce", "vegan", "gstat", "sp", "SpatialExtremes", "ggrepel", "kriging",
                   "plotly", "future", "mice", "nleqslv", "pbapply", "metR"), repos = snapshot)
install_pinned_source(
    pkg = "synergyfinder",
    expected_version = "3.21.0",
    expected_sha256 = "42d637e58463fc3f6c9eddd2e0d52dee94b7dbdd51c19d3cab46dd06a5d54aa8",
    urls = c(
        sprintf("https://bioconductor.org/packages/%s/bioc/src/contrib/synergyfinder_3.21.0.tar.gz", BIOC_VERSION),
        sprintf("https://bioconductor.org/packages/%s/bioc/src/contrib/Archive/synergyfinder/synergyfinder_3.21.0.tar.gz", BIOC_VERSION)
    ),
    filename = "synergyfinder_3.21.0.tar.gz"
)
stopifnot(as.character(packageVersion("drc")) == "4.0.0")

# The R documentation site builds in this image too: pkgdown::check_pkgdown() and build_site()
# need pkgdown plus the vignette toolchain, all from the same dated Posit snapshot.
docs <- c("pkgdown", "knitr", "rmarkdown")
install.packages(docs, repos = snapshot)

required <- c(cran, docs, "dunn.test", "drc", "limma", "ComplexHeatmap", "edgeR", "synergyfinder")
stopifnot(all(vapply(required, requireNamespace, logical(1), quietly = TRUE)))
stopifnot(packageVersion("ggplot2") >= "3.4.0")
stopifnot(
    as.character(packageVersion("dunn.test")) == "1.4.1",
    as.character(packageVersion("drc")) == "4.0.0",
    as.character(packageVersion("limma")) == "4.0.0",
    as.character(packageVersion("edgeR")) == "5.0.0",
    as.character(packageVersion("synergyfinder")) == "3.21.0",
    as.character(BiocManager::version()) == BIOC_VERSION
)

# Record a deterministic lock manifest (renv.lock equivalent) of every installed package in the image.
installed <- installed.packages()
installed <- installed[order(installed[, "Package"]), , drop = FALSE]
packages_lock <- setNames(
    lapply(seq_len(nrow(installed)), function(i) {
        list(
            Package = unname(installed[i, "Package"]),
            Version = unname(installed[i, "Version"]),
            Built = unname(installed[i, "Built"]),
            Priority = if (is.na(installed[i, "Priority"])) NULL else unname(installed[i, "Priority"])
        )
    }),
    unname(installed[, "Package"])
)
lock_manifest <- list(
    schema_version = 1L,
    r_version = as.character(getRversion()),
    r_version_string = R.version.string,
    platform = R.version$platform,
    arch = R.version[["arch"]],
    cran_snapshot_date = CRAN_SNAPSHOT_DATE,
    cran_repository = snapshot,
    bioconductor_version = as.character(BiocManager::version()),
    packages = packages_lock
)
dir.create("/opt/genefox/container", recursive = TRUE, showWarnings = FALSE)
jsonlite::write_json(lock_manifest, "/opt/genefox/container/r-validation-lock.json", auto_unbox = TRUE, pretty = TRUE)
