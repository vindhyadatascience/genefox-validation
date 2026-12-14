# Shared helpers for the R reference scripts (RNABrowser-8rb, RNABrowser-dq78.2).
#
# Every script sources this file, computes R's value for each literal a GeneFox test pins,
# and calls check() with the literal copied VERBATIM from the test (as a string, so the
# printed literal is exactly what the test file says) and the test's own tolerance.
# Nothing here changes a computation; it only prints, compares, and optionally writes
# `<name>.result.json` with structured validation metadata.

options(digits = 17, warn = 1)

.rref_rows <- list()
.rref_meta <- list(method = NULL, r_call = NULL)

set_meta <- function(method = NULL, r_call = NULL) {
  if (!is.null(method)) .rref_meta$method <<- as.character(method)[1]
  if (!is.null(r_call)) .rref_meta$r_call <<- as.character(r_call)[1]
  invisible(.rref_meta)
}

# Read pinned GeneFox literals: inside the GeneFox repository, reads `swift_path`
# directly; inside the standalone public validation bundle (which contains no app
# or Swift source), reads the data-only extract at `Scripts/r-reference/pinned/<name>.txt`.
read_pinned_source <- function(swift_path, fallback_name) {
  if (file.exists(swift_path)) {
    return(readLines(swift_path, warn = FALSE))
  }
  fb <- file.path("Scripts/r-reference/pinned", paste0(fallback_name, ".txt"))
  if (file.exists(fb)) {
    return(readLines(fb, warn = FALSE))
  }
  stop(sprintf("Missing pinned literal source: neither '%s' nor '%s' exists", swift_path, fb))
}

.rref_script_path <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", args, value = TRUE)
  if (length(hit) > 0) sub("^--file=", "", hit[1]) else ""
}

.rref_json_escape <- function(s) {
  s <- as.character(s)[1]
  s <- gsub("\\\\", "\\\\\\\\", s)
  s <- gsub("\"", "\\\\\"", s)
  s <- gsub("\n", "\\\\n", s)
  s <- gsub("\r", "\\\\r", s)
  s <- gsub("\t", "\\\\t", s)
  paste0("\"", s, "\"")
}

.rref_json_num <- function(x) {
  if (is.null(x) || length(x) == 0 || is.na(x) || !is.finite(x)) return("null")
  format(x, digits = 17, scientific = TRUE)
}

.rref_json_str_array <- function(xs) {
  if (length(xs) == 0) return("[]")
  paste0("[", paste(vapply(xs, .rref_json_escape, character(1)), collapse = ", "), "]")
}

.rref_package_versions <- function(si) {
  pkgs <- list()
  for (p in si$basePkgs) {
    pkgs[[p]] <- as.character(packageVersion(p))
  }
  if (!is.null(si$otherPkgs)) {
    for (p in names(si$otherPkgs)) {
      pkgs[[p]] <- as.character(si$otherPkgs[[p]]$Version)
    }
  }
  if (!is.null(si$loadedOnly)) {
    for (p in names(si$loadedOnly)) {
      if (is.null(pkgs[[p]])) pkgs[[p]] <- as.character(si$loadedOnly[[p]]$Version)
    }
  }
  pkgs[sort(names(pkgs))]
}

.rref_app_commit <- function() {
  env <- Sys.getenv("GENEFOX_APP_COMMIT", unset = "")
  if (nzchar(env)) return(env)
  out <- tryCatch(system2("git", c("rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE),
                  error = function(e) character(0))
  if (length(out) > 0 && nzchar(out[1])) trimws(out[1]) else ""
}

.rref_write_result_json <- function(rows, path) {
  si <- sessionInfo()
  r_ver <- paste0(R.version$major, ".", R.version$minor)
  pkgs <- .rref_package_versions(si)
  pkg_entries <- vapply(names(pkgs), function(k) {
    paste0(.rref_json_escape(k), ": ", .rref_json_escape(pkgs[[k]]))
  }, character(1))
  script_path <- .rref_script_path()
  script_name <- if (nzchar(script_path)) basename(script_path) else "unknown.R"
  method_name <- if (!is.null(.rref_meta$method)) .rref_meta$method else sub("\\.R$", "", script_name)
  r_call <- if (!is.null(.rref_meta$r_call)) .rref_meta$r_call else paste("Rscript", script_path)

  n_compared <- nrow(rows)
  n_fail <- sum(rows$result != "PASS")
  n_pass <- n_compared - n_fail
  abs_diffs <- as.numeric(rows$abs_diff)
  rel_diffs <- as.numeric(rows$rel_diff)
  max_abs <- if (length(abs_diffs) > 0 && any(is.finite(abs_diffs))) max(abs_diffs[is.finite(abs_diffs)]) else 0.0
  max_rel <- if (length(rel_diffs) > 0 && any(is.finite(rel_diffs))) max(rel_diffs[is.finite(rel_diffs)]) else NA_real_
  tolerances <- unique(as.character(rows$tolerance))
  test_refs <- unique(as.character(rows$where))
  date_utc <- format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  commit <- .rref_app_commit()

  row_objs <- vapply(seq_len(n_compared), function(i) {
    paste0(
      "    {",
      "\"where\": ", .rref_json_escape(rows$where[i]), ", ",
      "\"what\": ", .rref_json_escape(rows$what[i]), ", ",
      "\"literal\": ", .rref_json_escape(rows$literal[i]), ", ",
      "\"r_value\": ", .rref_json_escape(rows$r[i]), ", ",
      "\"abs_diff\": ", .rref_json_num(rows$abs_diff[i]), ", ",
      "\"rel_diff\": ", .rref_json_num(rows$rel_diff[i]), ", ",
      "\"tolerance\": ", .rref_json_escape(rows$tolerance[i]), ", ",
      "\"result\": ", .rref_json_escape(rows$result[i]),
      "}"
    )
  }, character(1))

  json <- paste0(
    "{\n",
    "  \"schema_version\": 1,\n",
    "  \"script\": ", .rref_json_escape(script_name), ",\n",
    "  \"method\": ", .rref_json_escape(method_name), ",\n",
    "  \"r_call\": ", .rref_json_escape(r_call), ",\n",
    "  \"r_version\": ", .rref_json_escape(r_ver), ",\n",
    "  \"packages\": {", paste(pkg_entries, collapse = ", "), "},\n",
    "  \"n_compared\": ", n_compared, ",\n",
    "  \"pass_count\": ", n_pass, ",\n",
    "  \"fail_count\": ", n_fail, ",\n",
    "  \"max_abs_diff\": ", .rref_json_num(max_abs), ",\n",
    "  \"max_rel_diff\": ", .rref_json_num(max_rel), ",\n",
    "  \"tolerances\": ", .rref_json_str_array(tolerances), ",\n",
    "  \"test_refs\": ", .rref_json_str_array(test_refs), ",\n",
    "  \"date_utc\": ", .rref_json_escape(date_utc), ",\n",
    "  \"app_commit\": ", .rref_json_escape(commit), ",\n",
    "  \"rows\": [\n", paste(row_objs, collapse = ",\n"), "\n  ]\n",
    "}\n"
  )
  writeLines(json, con = path, useBytes = TRUE)
}

# where: "path/to/Test.swift:LINE"; what: a short name; r: R's value;
# literal: the test's literal, verbatim, as a string; tol: the test's tolerance;
# kind: "abs" (|r - lit| <= tol), "rel" (|r - lit| <= tol * |lit|),
#       "relmax1" (|r - lit| <= tol * max(|lit|, 1), CoxRegressionTests.requireClose),
#       "exact" (r == lit, the test uses ==), "lt" (|r - lit| < tol, the test uses <).
check <- function(where, what, r, literal, tol = 0, kind = "abs", literal_hex = NULL) {
  # R's decimal scanner can round one ULP differently from Swift's correctly
  # rounded decimal literal. An explicitly supplied IEEE-754 hexadecimal value
  # preserves the Swift literal exactly; the original decimal stays in the table.
  lit <- as.numeric(if (is.null(literal_hex)) literal else literal_hex)
  if (is.na(r) && is.na(lit)) {
    d <- 0.0
    rel <- NA_real_
    ok <- TRUE
  } else if (is.infinite(r) && is.infinite(lit) && sign(r) == sign(lit)) {
    d <- 0.0
    rel <- 0.0
    ok <- TRUE
  } else {
    d <- abs(r - lit)
    rel <- if (is.finite(lit) && abs(lit) > 0) d / abs(lit) else NA_real_
    bound <- switch(kind,
      abs = tol, lt = tol, exact = 0,
      rel = tol * abs(lit),
      relmax1 = tol * max(abs(lit), 1))
    ok <- switch(kind,
      lt = isTRUE(d < bound),
      exact = isTRUE(r == lit),
      isTRUE(d <= bound))
  }
  .rref_rows[[length(.rref_rows) + 1]] <<- data.frame(
    where = where, what = what, literal = as.character(literal)[1],
    r = format(r, digits = 17), diff = format(d, digits = 3),
    abs_diff = d, rel_diff = rel,
    tolerance = if (kind == "exact") "== (exact)" else
      paste0(kind, " ", format(tol, digits = 3)),
    result = if (isTRUE(ok)) "PASS" else "FAIL",
    stringsAsFactors = FALSE)
  invisible(ok)
}

# Exact text / discrete comparison in the same report table.
check_text <- function(where, what, r, literal) {
  r_str <- as.character(r)[1]
  lit_str <- as.character(literal)[1]
  ok <- identical(r_str, lit_str)
  .rref_rows[[length(.rref_rows) + 1]] <<- data.frame(
    where = where, what = what, literal = lit_str,
    r = r_str, diff = if (ok) "0" else "differs",
    abs_diff = if (ok) 0.0 else NA_real_, rel_diff = NA_real_,
    tolerance = "identical()", result = if (ok) "PASS" else "FAIL",
    stringsAsFactors = FALSE)
  invisible(ok)
}

# A value the test does not pin but the reader may want (printed, not compared).
show <- function(what, x) {
  cat(sprintf("  %-46s %s\n", what, paste(format(x, digits = 17), collapse = ", ")))
}

section <- function(title) cat("\n## ", title, "\n", sep = "")

report <- function(json_path = NULL) {
  norm_rows <- lapply(.rref_rows, function(row) {
    if (!("abs_diff" %in% names(row))) row$abs_diff <- ifelse(row$result == "PASS", 0.0, NA_real_)
    if (!("rel_diff" %in% names(row))) row$rel_diff <- NA_real_
    row[, c("where", "what", "literal", "r", "diff", "abs_diff", "rel_diff", "tolerance", "result")]
  })
  rows <- do.call(rbind, norm_rows)
  cat("\n## Comparison against the pinned literals\n")
  w <- function(x, n) formatC(x, width = -n)
  cat(w("test file:line", 80), w("quantity", 44), w("literal", 24), w("R value", 24),
      w("|diff|", 10), w("tolerance", 16), "result\n")
  for (i in seq_len(nrow(rows))) {
    cat(w(rows$where[i], 80), w(rows$what[i], 44), w(rows$literal[i], 24),
        w(rows$r[i], 24), w(rows$diff[i], 10), w(rows$tolerance[i], 16),
        rows$result[i], "\n")
  }
  n_fail <- sum(rows$result != "PASS")
  cat(sprintf("\n%d literal(s) compared, %d PASS, %d FAIL\n",
              nrow(rows), nrow(rows) - n_fail, n_fail))
  cat("\n## sessionInfo()\n")
  print(sessionInfo())

  target_json <- json_path
  if (is.null(target_json) || !nzchar(target_json)) {
    env_path <- Sys.getenv("GENEFOX_R_RESULT_JSON", unset = "")
    if (nzchar(env_path)) {
      target_json <- env_path
    } else if (Sys.getenv("GENEFOX_R_WRITE_JSON", unset = "") == "1") {
      sp <- .rref_script_path()
      if (nzchar(sp)) target_json <- sub("\\.R$", ".result.json", sp)
    }
  }
  if (!is.null(target_json) && nzchar(target_json)) {
    .rref_write_result_json(rows, target_json)
  }
  invisible(n_fail)
}
