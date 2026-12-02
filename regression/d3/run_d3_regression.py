#!/usr/bin/env python3
"""Regression of definition set D3 (docs/DEFINITIONS.md sections 18-25) on real runs, against the numbers the projects
measured on 2 Dec 2026 (HANDOFF_2026-12-02_disegreg-D3-cell-strain-change-request_from-CELL-STRAIN.md, section 3).

Two groups, because the snapshots live in different places:
    mac   (M5)    Ni-Nb Mendelev 2022, 0.25 / 0.50 / 1.00 kT x d0 / d30 / d60 / d90, the LATEST snapshot on the Mac
                  (as zprofile-halves-ninb.py); Ni-Cu Lee-Shim MEAM d60 / d90, every offset with a manifest, latest snapshot
    cmmg          Ni-Au Zhou 2004, 0.25 kT x 4 characters, the last 6 round-2 snapshots (1.15-1.33 M MD steps; only on cmmg)

For every run it writes a manifest COPY into <out>/manifests (the project's own manifest is never changed): bulk controls
removed (this regression is about the halves), dumps as absolute paths, tensile_half = upper (cell builder: the upper half
lacks the slab; none for d0). The Zhou manifests are generated from the Mendelev manifest of the same character (same
cells): Zhou a_cell, dmu, x_iso from 07/mdmc-parameters.dat; dmu_coex = 0.4193 eV vs D0_19 (POTENTIAL-AUDIT, 2 Dec) and
x_coex = 0.0175 (coexistence x vs D0_19, CELL-STRAIN notes), z_gp scaled with a_cell. Then

    disegreg analyse  with D2, D3 and D3 with band w = 0 (definition file D3-w0.yaml, label "D3w0")
    -> <out>/D2, <out>/D3, <out>/D3w0 ; <out>/d3_halves_<group>.csv (per run and snapshot) ; summary on screen

Check of "D3 gives every D2 number": regression/d3/check_d3_vs_d2.py <out>/D2 <out>/D3.

Usage (see docs/REGRESSION_D3.md for the step-by-step recipe):
    python regression/d3/run_d3_regression.py mac  --root ~/Desktop/SIMULATIONS --out ~/Desktop/SIMULATIONS/DISEGREG-CACHE/D3-REGRESSION
    python regression/d3/run_d3_regression.py cmmg --root /cmmc/ptmp/$USER     --out /cmmc/ptmp/$USER/DISEGREG-JOBS/D3-REGRESSION
"""

from __future__ import annotations

import argparse
import copy
import csv
import glob
from pathlib import Path

import yaml

K_B = 8.617333262e-5
NBAU = "Nb-Au-AT-DISLOCS-Ni-ACE-EAM/07_MDMC-SOLUTE-SEGREGATION-T300-WHOLE-INTERIOR"
NICU = "Cu-AT-DISLOCS-Ni-EAM-MEAM-ACE/07_MDMC-CU-SEGREGATION-T300-COEX-OFFSETS"
CHARS = ("d0", "d30", "d60", "d90")
# the projects' own numbers (hand-off section 3): x_up / x_low per character, or (lower, upper) for Zhou
EXPECTED = {
    "Zhou2004-EAM": {"d0": (0.022, 0.022), "d30": (0.0171, 0.0273), "d60": (0.0137, 0.0318), "d90": (0.0130, 0.0334)},
    "Zhou2004-EAM_geo": {"d0": 0.0220, "d30": 0.0216, "d60": 0.0209, "d90": 0.0208},
    "Mendelev2022-EAMFS": {"d0": "1.00", "d30": "1.10-1.13", "d60": "1.19-1.22", "d90": "1.21-1.27"},
    "LeeShim2004-MEAM": {"d30": "1/0.83-0.86", "d60": "1/0.70-0.75", "d90": "1/0.70-0.75"},
}
ZHOU = {"a_cell": 3.54755, "dmu": 0.4179, "x_iso": 1.6359e-2, "dmu_coex": 0.4193, "x_coex": 0.0175}


def _load(p):
    with open(p) as f:
        return yaml.safe_load(f)


def _copy(m: dict, folder: Path, tensile: str) -> dict:
    m = copy.deepcopy(m)
    m["dumps"] = str(folder / Path(m["dumps"]).name) if not Path(m["dumps"]).is_absolute() else m["dumps"]
    if m.get("mc_stream") and not Path(m["mc_stream"]).is_absolute():
        m["mc_stream"] = str(folder / m["mc_stream"])
    m["bulk_control"] = None
    m.pop("bulk_control_samebox", None)
    m["bulk_control_reason"] = "D3 regression (run_d3_regression.py): per-half far field only, no bulk control"
    m["x_ref_source"] = "isotherm"
    m["tensile_half"] = tensile
    m["notes"] = "COPY for the D3 regression; the project's manifest is " + str(folder) + ". " + str(m.get("notes", ""))[:300]
    return m


def manifests_mac(root: Path):
    out = []
    for f in sorted(glob.glob(str(root / NBAU / "mdmc300K_d*_Mendelev2022-EAMFS_*kT-below-coex_dmu-3.0*" / "*.disegreg.yaml"))):
        if any(s in f for s in ("0.10kT", "2.00kT")):
            continue
        m = _load(f)
        out.append(("Mendelev2022-EAMFS", _copy(m, Path(f).parent, "none" if m["character"] == "d0" else "upper")))
    for f in sorted(glob.glob(str(root / NICU / "mdmc300K_d*_LeeShim2004-MEAM_*" / "*.disegreg.yaml"))):
        m = _load(f)
        out.append(("LeeShim2004-MEAM", _copy(m, Path(f).parent, "none" if m["character"] == "d0" else "upper")))
    return out


def manifests_cmmg(root: Path):
    out = []
    for ch in CHARS:
        tmpl = glob.glob(str(root / NBAU / f"mdmc300K_{ch}_Mendelev2022-EAMFS_0.25kT-below-coex_dmu-3.0170" / "*.disegreg.yaml"))
        if not tmpl:
            raise SystemExit(f"no Mendelev 0.25 kT {ch} manifest under {root / NBAU} (template for the Zhou manifest)")
        mt = _load(tmpl[0])
        run = f"mdmc300K_{ch}_Zhou2004-EAM_0.25kT-below-coex_dmu0.4179"
        folder = root / NBAU / run
        m = copy.deepcopy(mt)
        kT = K_B * 300.0
        m.update(run_id=run, potential="Zhou2004-EAM", solute_element="Au", a_cell=ZHOU["a_cell"],
                 a_cell_source="07/mdmc-parameters.dat Zhou2004-EAM 0.25 row (a_xT; SUPERSEDED row, +0.15 % offset)",
                 dmu=ZHOU["dmu"], dmu_lammps=ZHOU["dmu"], dmu_lammps_sign=1, dmu_coex=ZHOU["dmu_coex"],
                 dmu_coex_source="POTENTIAL-AUDIT 2 Dec: 0.4193 eV vs D0_19 (the run was labelled vs L1_2 0.4244)",
                 delta=round((ZHOU["dmu"] - ZHOU["dmu_coex"]) / kT, 4), x_iso=ZHOU["x_iso"],
                 x_iso_source="07/mdmc-parameters.dat Zhou2004-EAM 0.25 row (thread-02 up-scan)",
                 x_coex=ZHOU["x_coex"], x_coex_source="CELL-STRAIN 2 Dec / Ni-Au proposal: x at the D0_19 coexistence",
                 z_gp=round(float(mt["z_gp"]) * ZHOU["a_cell"] / float(mt["a_cell"]), 4),
                 z_gp_source=f"Mendelev manifest z_gp x a_cell(Zhou) / a_cell(Mendelev) (same builder cell, scaled about z = 0)",
                 dumps="*_quenched_step*.dump", mc_stream=f"{run}_mc-stream.dat")
        out.append(("Zhou2004-EAM", _copy(m, folder, "none" if ch == "d0" else "upper")))
    return out


def d3_w0(path: Path):
    from disegreg.definitions import load_definitions

    p = copy.deepcopy(load_definitions("D3").params)
    p["label"] = "D3w0"
    p["status"] = "D3 rev. 1 with cell_strain.band_half_width = 0 (regression only, not a definition set)"
    p["cell_strain"]["band_half_width"] = 0.0
    path.write_text(yaml.safe_dump(p, sort_keys=False))
    return path


def halves_table(out: Path, label: str):
    """Per run and snapshot: the D3 quantities from the Stage-2 tables."""
    from disegreg.results import read_table

    rows = []
    for f in sorted((out / label).glob(f"*_stage2_{label}.csv")):
        by = {}
        for r in read_table(f):
            if r["basis"] or r["ref"]:
                continue
            by.setdefault((r["run_id"], r["timestep"]), {})[(r["quantity"], r["region"])] = r["value"]
        for (run, ts), v in sorted(by.items()):
            rows.append({"definition_set": label, "run_id": run, "timestep": ts,
                         "c_B": v.get(("c", "B")), "c_B-": v.get(("c", "B-")), "c_B+": v.get(("c", "B+")),
                         "N_B-": v.get(("N", "B-")), "N_B+": v.get(("N", "B+")),
                         "ratio_up_low": v.get(("half_ratio_B", "")), "c_Bstar": v.get(("c_Bstar", "")),
                         "tensile_half": v.get(("tensile_half", "")), "layer_lower": v.get(("layer_count_lower", "")),
                         "layer_upper": v.get(("layer_count_upper", "")), "layer_rel_diff": v.get(("layer_rel_diff", "")),
                         "layer_rel_diff_expected": v.get(("layer_rel_diff_expected", "")),
                         "b_y_sign": v.get(("b_y_sign", "")), "nuclei_B+": v.get(("monitor_n_nuclei", "B+"))})
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("group", choices=("mac", "cmmg"))
    ap.add_argument("--root", required=True, help="folder holding the project folders (M5: ~/Desktop/SIMULATIONS, cmmg: PTMP)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--last", type=int, default=None, help="snapshots per run (default: mac 1, cmmg 6)")
    ap.add_argument("--only-tables", action="store_true", help="skip the analysis, only rebuild the tables")
    a = ap.parse_args()
    root, out = Path(a.root).expanduser(), Path(a.out).expanduser()
    last = a.last or (1 if a.group == "mac" else 6)
    (out / "manifests").mkdir(parents=True, exist_ok=True)
    runs = manifests_mac(root) if a.group == "mac" else manifests_cmmg(root)
    from disegreg import manifest as man

    files = []
    for pot, m in runs:
        if not glob.glob(m["dumps"]):
            print(f"skipped (no dumps here): {m['run_id']}")
            continue
        errs = man.validate(m)
        if errs:
            raise SystemExit(f"{m['run_id']}: manifest copy invalid: {errs}")
        f = out / "manifests" / f"{m['run_id']}.d3-regression.yaml"
        f.write_text(yaml.safe_dump(m, sort_keys=False))
        files.append(str(f))
    print(f"{len(files)} manifests -> {out / 'manifests'}")
    from disegreg.cli import main as disegreg

    labels = {"D2": "D2", "D3": "D3", "D3w0": str(d3_w0(out / "D3-w0.yaml"))}
    if not a.only_tables:
        for lab, dset in labels.items():
            (out / lab).mkdir(exist_ok=True)
            print(f"==== disegreg analyse, {lab} ({dset}), last {last} snapshot(s) per run")
            rc = disegreg(["analyse", *files, "--out", str(out / lab), "--definitions", dset, "--last", str(last),
                           "--no-proposals"])
            if rc:
                print(f"WARNING: disegreg analyse returned {rc} for {lab}")
    rows = halves_table(out, "D3") + halves_table(out, "D3w0")
    if not rows:
        raise SystemExit("no Stage-2 tables found")
    table = out / f"d3_halves_{a.group}.csv"
    with open(table, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"\nper-snapshot table -> {table}\n")
    print(f"{'set':5s} {'run':62s} {'step':>8s} {'c_B-':>8s} {'c_B+':>8s} {'up/low':>6s} {'c_B*':>8s} {'tens':>4s} "
          f"{'layers lo/up':>13s}  project (2 Dec)")
    pots = {m["run_id"]: (p, m["character"]) for p, m in runs}
    for r in rows:
        pot, ch = pots.get(r["run_id"], ("?", "?"))
        exp = EXPECTED.get(pot, {}).get(ch, "")
        if pot == "Zhou2004-EAM" and exp:
            exp = f"low/up {exp[0]}/{exp[1]}, geo {EXPECTED['Zhou2004-EAM_geo'][ch]}"
        f = (lambda x: f"{x:8.5f}" if isinstance(x, float) else f"{'-':>8s}")
        print(f"{r['definition_set']:5s} {r['run_id'][:62]:62s} {r['timestep']:8d} {f(r['c_B-'])} {f(r['c_B+'])} "
              f"{(r['ratio_up_low'] or float('nan')):6.3f} {f(r['c_Bstar'])} {r['tensile_half']!s:>4s} "
              f"{r['layer_lower']!s:>6s}/{r['layer_upper']!s:<6s}  {exp}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
