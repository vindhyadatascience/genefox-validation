# GEO collection treatment counts, cross-study overlap and the collection snapshot identity
# (RNABrowser-67y.9) in base R, independently of GeneFox.
#
# The convention under test is counting, not a model: a dataset's matched subject count is
# length(unique(identifier)) over samples with exactly one explicit patient/subject/
# individual/donor identifier and a treatment-like characteristic matching any requested
# name (ASCII case-insensitive fixed substring, grepl(fixed = TRUE) on tolower()). Samples
# are counted once however many names match. The dataset-local total is sum() over datasets;
# the sample-linked total counts connected components (identities joined only where two
# series list the same GSM and both give it an identifier) that contain a matched subject,
# and is NA when a component joins two identities of one series. A combination mention is
# one of + & , ; in the value, or a whole token plus/and/combination/combined/combo.
# The snapshot identifier is tools::sha256sum (R >= 4.5) of the canonical text documented
# on GEOCollectionSnapshot. The fixtures carry no negated/ambiguous mentions, so the
# withholding rules (tested elsewhere) are not re-implemented here.
#
# The SOFT fixtures are read verbatim from the Swift test file (its multi-line literals,
# with the closing-delimiter indentation removed exactly as Swift does), so both sides hash
# the same bytes.
#
# Run (from the repo root):
#   docker run --rm --platform linux/amd64 -v "$PWD":/work:ro -w /work rocker/r-ver:4.6.1 \
#     Rscript Scripts/r-reference/geo_collection_counts.R
source("Scripts/r-reference/_common.R")

O <- "FoxKit/Tests/FoxCoreTests/GEOCollectionOverlapTests.swift"
swift <- read_pinned_source(O, "geo_collection_counts")

# Text literals (digests, identifiers) compared exactly, in the same report table.
check_text <- function(where, what, r, literal) {
  ok <- identical(r, literal)
  .rref_rows[[length(.rref_rows) + 1]] <<- data.frame(
    where = where, what = what, literal = literal, r = r, diff = if (ok) "0" else "differs",
    tolerance = "identical()", result = if (ok) "PASS" else "FAIL", stringsAsFactors = FALSE)
  invisible(ok)
}

fixture <- function(name) {
  start <- grep(paste0("static let ", name, " = \"\"\"$"), swift)
  stopifnot(length(start) == 1)
  end <- start + which(trimws(swift[(start + 1):length(swift)]) == "\"\"\"")[1]
  indent <- sub("\"\"\"$", "", swift[end])
  body <- swift[(start + 1):(end - 1)]
  stopifnot(all(startsWith(body, indent)))
  paste(substring(body, nchar(indent) + 1), collapse = "\n")
}

sha256_text <- function(text) {
  f <- tempfile()
  on.exit(unlink(f))
  writeBin(charToRaw(enc2utf8(text)), f)
  unname(tools::sha256sum(f))
}

namespace_of <- function(key) {
  k <- gsub("[-_]", " ", trimws(tolower(key)))
  for (ns in c("patient", "subject", "individual", "donor")) {
    if (k %in% paste0(ns, c("", " id", " identifier", " number", " no", " #", "id"))) return(ns)
  }
  NA_character_
}

parse_soft <- function(text, accession) {
  rows <- list(); gsm <- NA_character_
  for (line in strsplit(text, "\n", fixed = TRUE)[[1]]) {
    if (startsWith(line, "^SAMPLE = ")) { gsm <- sub("^\\^SAMPLE = ", "", line); next }
    if (startsWith(line, "^")) { gsm <- NA_character_; next }
    if (is.na(gsm) || !startsWith(line, "!Sample_characteristics_ch")) {
      if (!is.na(gsm) && !(gsm %in% vapply(rows, `[[`, "", "gsm")))
        rows[[length(rows) + 1]] <- list(gsm = gsm, key = NA, value = NA)
      next
    }
    raw <- sub("^[^=]* = ", "", line)
    rows[[length(rows) + 1]] <- list(gsm = gsm, key = trimws(sub(":.*$", "", raw)),
                                     value = trimws(sub("^[^:]*:", "", raw)))
  }
  df <- do.call(rbind, lapply(rows, as.data.frame, stringsAsFactors = FALSE))
  df$dataset <- accession
  df
}

is_treatment_key <- function(key) grepl("treatment|treated|therapy|drug|medication|intervention", tolower(key))
matches_any <- function(value, terms) any(vapply(tolower(terms), grepl, NA, tolower(value), fixed = TRUE))
is_combination <- function(value) {
  grepl("[+&,;]", value) ||
    any(strsplit(tolower(value), "[^a-z0-9]+")[[1]] %in% c("plus", "and", "combination", "combined", "combo"))
}

# One row per sample: dataset, gsm, identity ("" when none), matched, combination.
samples_of <- function(df, terms) {
  out <- lapply(unique(df$gsm), function(g) {
    s <- df[df$gsm == g & !is.na(df$key), ]
    ns <- vapply(s$key, namespace_of, "")
    ids <- unique(paste(ns[!is.na(ns)], s$value[!is.na(ns)], sep = "\t"))
    tr <- s[is_treatment_key(s$key) & vapply(s$value, matches_any, NA, terms), ]
    data.frame(dataset = df$dataset[1], gsm = g, identity = if (length(ids) == 1) ids else "",
               matched = nrow(tr) > 0, combination = nrow(tr) > 0 && any(vapply(tr$value, is_combination, NA)),
               stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
}

dataset_counts <- function(s) {
  m <- s[s$matched & s$identity != "", ]
  c(subjects = length(unique(m$identity)), samples = sum(s$matched),
    combination_samples = sum(s$matched & s$combination),
    combination_subjects = length(unique(m$identity[m$combination])))
}

# Union-find over "dataset|identity" nodes joined by shared GSMs.
linked_total <- function(all) {
  node <- paste(all$dataset, all$identity, sep = "|")
  parent <- setNames(unique(node[all$identity != ""]), unique(node[all$identity != ""]))
  root <- function(x) { while (parent[[x]] != x) x <- parent[[x]]; x }
  shared <- names(which(table(all$gsm) > 1))
  for (g in shared) {
    n <- node[all$gsm == g & all$identity != ""]
    if (length(n) > 1) for (k in n[-1]) {
      a <- root(n[1]); b <- root(k)
      if (a != b) parent[[max(a, b)]] <- min(a, b)
    }
  }
  matched <- unique(node[all$matched & all$identity != ""])
  roots <- vapply(matched, root, "")
  comp <- vapply(names(parent), root, "")
  conflict <- vapply(unique(comp), function(r) anyDuplicated(sub("\\|.*$", "", names(comp)[comp == r])) > 0, NA)
  names(conflict) <- unique(comp)
  list(total = if (any(conflict[roots])) NA_integer_ else length(unique(roots)),
       groups = sum(table(comp) > 1), conflicting = sum(conflict), shared = shared)
}

terms <- c("cisplatin", "CDDP", "platinol")
gse10 <- fixture("gse10"); gse11 <- fixture("gse11"); gse12 <- fixture("gse12")
s10 <- samples_of(parse_soft(gse10, "GSE10"), terms)
s11 <- samples_of(parse_soft(gse11, "GSE11"), terms)
s12 <- samples_of(parse_soft(gse12, "GSE12"), terms)

section("GSE10 alone: aliases, repeated visits, combinations")
c10 <- dataset_counts(s10); show("GSE10 counts", c10)
check(paste0(O, ":72"), "matched subjects (term + aliases)", c10[["subjects"]], "3", kind = "exact")
check(paste0(O, ":73"), "matched samples", c10[["samples"]], "4", kind = "exact")
c10t <- dataset_counts(samples_of(parse_soft(gse10, "GSE10"), "cisplatin"))
check(paste0(O, ":79"), "matched subjects (term only)", c10t[["subjects"]], "1", kind = "exact")
check(paste0(O, ":92"), "combination samples", c10[["combination_samples"]], "2", kind = "exact")
check(paste0(O, ":93"), "combination subjects", c10[["combination_subjects"]], "2", kind = "exact")

section("GSE10 + GSE11: overlap only through the shared GSM")
c11 <- dataset_counts(s11); show("GSE11 counts", c11)
check(paste0(O, ":112"), "GSE11 matched subjects", c11[["subjects"]], "2", kind = "exact")
check(paste0(O, ":113"), "GSE11 matched samples", c11[["samples"]], "2", kind = "exact")
check(paste0(O, ":114"), "dataset-local total (sum)", c10[["subjects"]] + c11[["subjects"]], "5", kind = "exact")
l1011 <- linked_total(rbind(s10, s11)); show("shared GSMs", l1011$shared)
check(paste0(O, ":115"), "sample-linked total", l1011$total, "4", kind = "exact")
check(paste0(O, ":118"), "linked groups", l1011$groups, "1", kind = "exact")
show("equal identifier text across series (never merged)",
     intersect(s10$identity[s10$identity != ""], s11$identity[s11$identity != ""]))

section("GSE10 + GSE11 with GSMs renamed: no shared sample, no merge")
s11r <- samples_of(parse_soft(gsub("GSM104", "GSM904", gsub("GSM102", "GSM902", gse11, fixed = TRUE), fixed = TRUE), "GSE11"), terms)
lr <- linked_total(rbind(s10, s11r))
check(paste0(O, ":141"), "sample-linked total without shared GSMs", lr$total, "5", kind = "exact")

section("GSE10 + GSE12: conflicting link withholds the linked total")
c12 <- dataset_counts(s12)
check(paste0(O, ":148"), "dataset-local total (sum)", c10[["subjects"]] + c12[["subjects"]], "5", kind = "exact")
l1012 <- linked_total(rbind(s10, s12))
show("sample-linked total (NA = withheld)", l1012$total)
check(paste0(O, ":150"), "linked groups", l1012$groups, "1", kind = "exact")
check(paste0(O, ":152"), "conflicting groups", l1012$conflicting, "1", kind = "exact")

section("Collection snapshot identity")
h10 <- sha256_text(gse10); h11 <- sha256_text(gse11)
canonical <- paste0("geo-collection-snapshot/v1\n",
                    "5:GSE10\tloaded\t", h10, "\t5\n",
                    "5:GSE11\tloaded\t", h11, "\t4\n",
                    "5:GSE13\tunavailable\t\t\n")
check_text(paste0(O, ":168"), "GSE10 SOFT sha256", h10, "c80a7c6949b76304837d1fe298ed515fee622392bb9dfcec32f83791fde70779")
check_text(paste0(O, ":169"), "GSE11 SOFT sha256", h11, "fef7cfac6845eebf02bf38b66e59e7b3f6c7afd6895ad35304ccfdf79cda24fb")
check_text(paste0(O, ":171"), "snapshot identifier", paste0("sha256:", sha256_text(canonical)),
           "sha256:2ad476b14b18cd0e9df3e3a4594acb15681f346d39ef9e703c33a7102ed4193c")

quit(status = if (report() > 0) 1 else 0)
