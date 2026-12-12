#!/usr/bin/env python3
"""Regression of definition set D4 (docs/DEFINITIONS.md section 26) on real runs: D4 must give every D3 number of a run
WITH a coexistence line unchanged -- in every table, including the results table and Stage 4 (whose ordering code changed).

Three passes over the same manifests (the projects' own manifests and the demo manifests, read only):
    v030-D3   disegreg v0.3.0 (a git worktree of the tag, given with --old-code), definition set D3  = the reference
    new-D3    this checkout, D3   (the code change alone)
    new-D4    this checkout, D4   (code + definition change)
Each pass: `disegreg analyse` (bulk controls first, automatic x_bc), `disegreg table`, `disegreg across`.

Run sets (both on the M5):
    demo      examples/stage4/manifests/{nbau,nicu,turlo} -- the 59 runs of the v0.2 demo (Stage 4 with McLean sites)
    mendelev  Nb-Au-AT-DISLOCS 07: the 14 Mendelev2022-EAMFS runs that name a bulk control, with the 7 controls of
              thread 11 (stress-free small8788 + same-box d0box): exercises x_bc, x_sb and the section-15 rules
Then  python regression/d4/check_d4_vs_d3.py <out>/v030-D3/<set> <out>/new-D4/<set>  (and new-D3) -- cell by cell.

Usage (M5, env disegreg; Stage-1 data from the cache):
    git worktree add <scratch>/disegreg-v0.3.0 v0.3.0
    python regression/d4/run_d4_regression.py --old-code <scratch>/disegreg-v0.3.0 \
        --out ~/Desktop/SIMULATIONS/DISEGREG-CACHE/D4-REGRESSION_2026-12
"""

from __future__ import annotations

import argparse
import glob
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SIM = Path("~/Desktop/SIMULATIONS").expanduser()
NBAU = SIM / "Nb-Au-AT-DISLOCS-Ni-ACE-EAM"
NEUTRAL = Path("/")   # working directory of the subprocesses


def manifests(name: str) -> list[str]:
    if name == "demo":
        return sorted(glob.glob(str(ROOT / "examples/stage4/manifests/*/*.yaml")))
    if name == "mendelev":
        runs = [f for f in sorted(glob.glob(str(NBAU / "07_*/mdmc300K_d*_Mendelev2022-EAMFS_*/*.disegreg.yaml")))
                if "\nbulk_control: " in Path(f).read_text() and "\nbulk_control: null" not in Path(f).read_text()]
        return sorted(glob.glob(str(NBAU / "11_BULK-CONTROLS-NB-MENDELEV-300K/*/*.disegreg.yaml"))) + runs
    raise ValueError(name)


def disegreg(code: Path | None, *args) -> None:
    env = dict(os.environ)
    if code is not None:   # the old release: its folder first on the path (checked below)
        env["PYTHONPATH"] = str(code)
    cmd = [sys.executable, "-m", "disegreg.cli", *map(str, args)]
    print("$ disegreg", " ".join(map(str, args[:1])), "...", flush=True)
    subprocess.run(cmd, check=True, env=env, cwd=NEUTRAL)   # not the repo folder: its disegreg/ would shadow PYTHONPATH


def which(code: Path | None) -> str:
    env = dict(os.environ)
    if code is not None:
        env["PYTHONPATH"] = str(code)
    return subprocess.run([sys.executable, "-c", "import disegreg; print(disegreg.__version__, disegreg.__file__)"],
                          env=env, capture_output=True, text=True, check=True, cwd=NEUTRAL).stdout.strip()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--old-code", required=True, help="git worktree of the tag v0.3.0")
    ap.add_argument("--out", required=True)
    ap.add_argument("--sets", nargs="+", default=["demo", "mendelev"])
    ap.add_argument("--passes", nargs="+", default=["v030-D3", "new-D3", "new-D4"])
    a = ap.parse_args()
    old, out = Path(a.old_code).expanduser().resolve(), Path(a.out).expanduser()
    v_old, v_new = which(old), which(None)
    print(f"old code: {v_old}\nnew code: {v_new}")
    if not v_old.startswith("0.3.0 ") or str(old) not in v_old:
        raise SystemExit("the old code is not v0.3.0 from --old-code")
    passes = {"v030-D3": (old, "D3"), "new-D3": (None, "D3"), "new-D4": (None, "D4")}
    for s in a.sets:
        files = manifests(s)
        print(f"==== set {s}: {len(files)} manifests")
        for p in a.passes:
            code, label = passes[p]
            o = out / p / s
            o.mkdir(parents=True, exist_ok=True)
            t0 = time.time()
            disegreg(code, "analyse", *files, "--out", o, "--definitions", label, "--no-proposals")
            disegreg(code, "table", o, "--out", out / p / f"results_{s}.csv")
            extra = ["--sites", ROOT / "examples/stage4/sites.yaml"] if s == "demo" else []
            disegreg(code, "across", o, "--out", out / p / f"stage4_{s}.csv", *extra)
            print(f"---- {p} {s}: {time.time() - t0:.0f} s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
