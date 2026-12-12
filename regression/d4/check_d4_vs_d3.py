#!/usr/bin/env python3
"""D4 must give every D3 number of a run with a coexistence line unchanged: compare two passes cell by cell.

    python regression/d4/check_d4_vs_d3.py <out>/v030-D3 <out>/new-D4 [--sets demo mendelev]

Per set: every per-run table (stage2, stage3, gammaR) and the set's results table (results_<set>.csv) and Stage-4 table
(stage4_<set>.csv). Every row of A must exist in B with the same value in every column of A except definition_set,
tool_version (and the file-name label). Columns only in B (v0.4: dmu, dmu_2, coex_line) are counted, not compared.
Exit code 0 = every number identical.
"""

from __future__ import annotations

import argparse
import csv
from collections import Counter
from pathlib import Path

IGNORE = {"definition_set", "tool_version"}
KEYS = {"stage2": ("snapshot", "quantity", "region", "basis", "ref"), "stage3": ("quantity", "region", "basis", "ref"),
        "gammaR": ("R", "basis", "ref"),
        "results": ("run_id", "quantity", "region", "basis", "ref"),
        "stage4": ("analysis", "project", "potential", "character", "temperature", "family", "quantity", "region",
                   "basis", "ref", "runs")}


def rows(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def keyed(rs, keys):
    out, seen = {}, Counter()
    for r in rs:
        k = tuple(r[c] for c in keys)
        seen[k] += 1
        out[k + (seen[k],)] = r
    return out


def compare(fa: Path, fb: Path, kind: str, tally: dict) -> int:
    ra, rb = rows(fa), rows(fb)
    new_cols = (set(rb[0]) - set(ra[0])) if ra and rb else set()
    for c in new_cols:
        tally["new_columns"][(kind, c)] += 1
    ka, kb = keyed(ra, KEYS[kind]), keyed(rb, KEYS[kind])
    bad = 0
    for k in set(ka) - set(kb):
        print(f"{fa.name}: row {k} missing in B")
        bad += 1
    for k in set(kb) - set(ka):
        print(f"{fb.name}: extra row {k} in B")
        bad += 1
    for k in set(ka) & set(kb):
        for c, v in ka[k].items():
            if c in IGNORE:
                continue
            tally["cells"] += 1
            if v != kb[k].get(c):
                bad += 1
                if bad <= 20:
                    print(f"{fa.name}: {k} column {c}: A {v!r} != B {kb[k].get(c)!r}")
    tally["tables"] += 1
    tally["rows"][kind] += len(ka)
    return bad


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("a")
    ap.add_argument("b")
    ap.add_argument("--sets", nargs="+", default=["demo", "mendelev"])
    x = ap.parse_args()
    A, B = Path(x.a), Path(x.b)
    tally = {"cells": 0, "tables": 0, "rows": Counter(), "new_columns": Counter()}
    bad = 0
    for s in x.sets:
        for fa in sorted((A / s).glob("*_stage[23]_*.csv")) + sorted((A / s).glob("*_gammaR_*.csv")):
            run, kind, lab = fa.stem.rsplit("_", 2)
            hits = list((B / s).glob(f"{run}_{kind}_*.csv"))
            if len(hits) != 1:
                print(f"MISSING in B: {run}_{kind}")
                bad += 1
                continue
            bad += compare(fa, hits[0], kind, tally)
        for kind in ("results", "stage4"):
            fa, fb = A / f"{kind}_{s}.csv", B / f"{kind}_{s}.csv"
            if not fa.is_file() or not fb.is_file():
                print(f"MISSING: {fa} or {fb}")
                bad += 1
                continue
            bad += compare(fa, fb, kind, tally)
    print(f"{tally['tables']} tables, {sum(tally['rows'].values())} rows, {tally['cells']} cells compared, "
          f"{bad} differences  ({A.name} vs {B.name})")
    print("  rows per kind: " + ", ".join(f"{k} {n}" for k, n in sorted(tally["rows"].items())))
    for (kind, c), n in sorted(tally["new_columns"].items()):
        print(f"  new column in B ({kind}): {c} ({n} tables)")
    return 0 if bad == 0 and tally["tables"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
