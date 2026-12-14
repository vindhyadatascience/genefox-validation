#!/usr/bin/env python3
"""Aggregate Scripts/r-reference/*.result.json and LIVE R agreement logs into validation.json
stamped with the GeneFox version, commit, and pinned R image digest (RNABrowser-dq78.2)."""

from __future__ import annotations

import argparse
import json
import re
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

LIVE_LINE_RE = re.compile(
    r"^(?P<key>(?:DOSE|SINGLE_DOSE|VIOLIN|CROSS_STUDY|STRUCTURAL_VARIANT|TICK_FORMAT)_[A-Z0-9_]+|R_SCRIPT_AGREEMENT)[=\s]+(?P<detail>.+)$"
)
MAX_DIFF_RE = re.compile(r"max_(?P<kind>abs|rel)_diff=(?P<val>[0-9eE.+\-]+)")


def parse_live_log(text: str) -> list[dict[str, Any]]:
    """Extract structured records from LIVE Swift R-agreement test output."""
    entries: list[dict[str, Any]] = []
    for raw in text.splitlines():
        line = raw.strip()
        m = LIVE_LINE_RE.match(line)
        if not m:
            continue
        key = m.group("key")
        detail = m.group("detail").strip()
        diffs: dict[str, float] = {}
        for dm in MAX_DIFF_RE.finditer(detail):
            try:
                diffs[f"max_{dm.group('kind')}_diff"] = float(dm.group("val"))
            except ValueError:
                pass
        entry: dict[str, Any] = {"suite": key, "detail": detail}
        entry.update(diffs)
        entries.append(entry)
    return entries


def aggregate(
    reference_dir: Path,
    genefox_version: str,
    app_commit: str,
    image_digest: str,
    live_logs: list[Path] | None = None,
) -> dict[str, Any]:
    """Load every *.result.json under reference_dir plus optional live logs into one report."""
    scripts: list[dict[str, Any]] = []
    total_compared = 0
    total_pass = 0
    total_fail = 0
    max_abs: float | None = None
    max_rel: float | None = None

    for path in sorted(reference_dir.glob("*.result.json")):
        data = json.loads(path.read_text(encoding="utf-8"))
        n_comp = int(data.get("n_compared", 0))
        n_pass = int(data.get("pass_count", 0))
        n_fail = int(data.get("fail_count", 0))
        total_compared += n_comp
        total_pass += n_pass
        total_fail += n_fail
        s_abs = data.get("max_abs_diff")
        s_rel = data.get("max_rel_diff")
        if isinstance(s_abs, (int, float)):
            max_abs = s_abs if max_abs is None else max(max_abs, float(s_abs))
        if isinstance(s_rel, (int, float)):
            max_rel = s_rel if max_rel is None else max(max_rel, float(s_rel))
        scripts.append({
            "script": data.get("script", path.name),
            "method": data.get("method", path.stem),
            "r_call": data.get("r_call", ""),
            "r_version": data.get("r_version", ""),
            "packages": data.get("packages", {}),
            "n_compared": n_comp,
            "pass_count": n_pass,
            "fail_count": n_fail,
            "max_abs_diff": s_abs,
            "max_rel_diff": s_rel,
            "tolerances": data.get("tolerances", []),
            "test_refs": data.get("test_refs", []),
            "date_utc": data.get("date_utc", ""),
            "app_commit": data.get("app_commit", app_commit),
        })

    live_suites: list[dict[str, Any]] = []
    for lp in (live_logs or []):
        live_suites.extend(parse_live_log(lp.read_text(encoding="utf-8", errors="replace")))

    return {
        "schema_version": 1,
        "genefox_version": genefox_version,
        "app_commit": app_commit,
        "r_image_digest": image_digest,
        "generated_at_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "summary": {
            "scripts_total": len(scripts),
            "scripts_passing": sum(1 for s in scripts if s["fail_count"] == 0),
            "literals_compared": total_compared,
            "literals_passing": total_pass,
            "literals_failing": total_fail,
            "max_abs_diff": max_abs,
            "max_rel_diff": max_rel,
            "live_suites_total": len(live_suites),
        },
        "scripts": scripts,
        "live_suites": live_suites,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Aggregate R validation results into validation.json.")
    parser.add_argument("--dir", default="Scripts/r-reference", help="Directory containing *.result.json files.")
    parser.add_argument("--genefox-version", required=True, help="GeneFox release version (e.g. 1.2.0).")
    parser.add_argument("--app-commit", required=True, help="Git commit SHA validated.")
    parser.add_argument("--image-digest", required=True, help="Pinned R container image digest (sha256:...).")
    parser.add_argument("--live-log", action="append", default=[], help="Optional LIVE R agreement test log file.")
    parser.add_argument("--out", required=True, help="Output validation.json path.")
    parser.add_argument("--allow-failures", action="store_true", help="Exit 0 even if fail_count > 0.")
    args = parser.parse_args(argv)

    result = aggregate(
        reference_dir=Path(args.dir),
        genefox_version=args.genefox_version,
        app_commit=args.app_commit,
        image_digest=args.image_digest,
        live_logs=[Path(p) for p in args.live_log],
    )
    Path(args.out).write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    if result["summary"]["literals_failing"] > 0 and not args.allow_failures:
        sys.stderr.write(f"Validation failed: {result['summary']['literals_failing']} failing literal(s)\n")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
