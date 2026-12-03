#!/usr/bin/env python3
"""D3 must give every D2 number unchanged: compare two analyses of the same runs, cell by cell.

    python regression/d3/check_d3_vs_d2.py <out>/D2 <out>/D3

For every run and table (stage2, stage3, gammaR): every D2 row must exist in the D3 table with the same value in every
column except definition_set, tool_version -- and, in the Gamma(R) tables, role: D3 section 19 changes the ROLE of the
rows vs c_B and (with an accepted x_bc) x_iso to "diagnostic"; those role changes are counted and listed, not errors.
Rows only in D3 (the section 18-25 additions) are counted per quantity. Exit code 0 = every D2 number identical.
"""

from __future__ import annotations

import csv
import sys
from collections import Counter
from pathlib import Path

IGNORE = {"definition_set", "tool_version"}
KEYS = {"stage2": ("snapshot", "quantity", "region", "basis", "ref"), "stage3": ("quantity", "region", "basis", "ref"),
        "gammaR": ("R", "basis", "ref")}


def rows(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def main(a: str, b: str) -> int:
    a, b = Path(a), Path(b)
    bad, n_cells, n_tables = 0, 0, 0
    extra, roles = Counter(), Counter()
    for fa in sorted(a.glob("*_D2.csv")):
        kind = fa.stem.rsplit("_", 2)[-2]
        if kind not in KEYS:
            continue
        fb = b / fa.name.replace("_D2.csv", "_D3.csv")
        if not fb.is_file():
            print(f"MISSING in {b}: {fb.name}")
            bad += 1
            continue
        ka = {tuple(r[k] for k in KEYS[kind]): r for r in rows(fa)}
        kb = {tuple(r[k] for k in KEYS[kind]): r for r in rows(fb)}
        for k in set(kb) - set(ka):
            extra[(kind, kb[k].get("quantity", "Gamma(R) " + kb[k]["ref"]))] += 1
        for k in set(ka) - set(kb):
            print(f"{fa.name}: row {k} missing in D3")
            bad += 1
        for k in set(ka) & set(kb):
            for c, v in ka[k].items():
                if c in IGNORE:
                    continue
                if kind == "gammaR" and c == "role":
                    if v != kb[k][c]:
                        roles[(k[2], v, kb[k][c])] += 1
                    continue
                n_cells += 1
                if v != kb[k].get(c):
                    print(f"{fa.name}: {k} column {c}: D2 {v!r} != D3 {kb[k].get(c)!r}")
                    bad += 1
        n_tables += 1
    print(f"{n_tables} tables, {n_cells} D2 cells compared, {bad} differences")
    for (ref, r2, r3), n in sorted(roles.items()):
        print(f"  role change (D3 section 19), ref {ref}: {r2!r} -> {r3!r} in {n} rows")
    for (kind, q), n in sorted(extra.items()):
        print(f"  new in D3 ({kind}): {q}: {n} rows")
    return 0 if bad == 0 and n_tables else 1


if __name__ == "__main__":
    raise SystemExit(main(*sys.argv[1:3]))
