"""Definition set D4 (docs/DEFINITIONS.md section 26): runs WITHOUT a coexistence line (coex_line none). Synthetic only."""

import copy
import dataclasses
import json
from pathlib import Path

import numpy as np
import pytest
import yaml

from disegreg import manifest
from disegreg.cellstrain import stage3_rows
from disegreg.definitions import load_definitions
from disegreg.results import DIAG_IV_NOT_TESTED, diagnostic_iv, read_table
from test_cellstrain import _bulk_snapshot, _manifest, strained_snapshot

NA = "not applicable (no coexistence line)"


def _no_line(run_id, folder, **kw):
    """A manifest without a coexistence line: no dmu_coex, no delta; the reason in dmu_coex_source."""
    m = _manifest(run_id, folder, coex_line="none", dmu_coex_source="no first-order gap at 300 K (test)", **kw)
    del m["dmu_coex"], m["delta"]
    return m


DIS = dict(character="d90", frame={"X": [1, -1, 0], "Y": [1, 1, -2], "Z": [1, 1, 1]}, frame_source="t",
           z_gp_source="t", start_type="bottom-up")


# --------------------------------------------------------------------------------------------- manifest (26.1, 26.2)
def test_manifest_without_line_valid():
    run = _no_line("R", "R", bulk_control="B", x_ref_source="bulk_control", z_gp=0.0, **DIS)
    assert manifest.validate(run) == []
    bc = _no_line("B", "B", cell_type="bulk_control", n_atoms=1000)
    assert manifest.validate(bc) == []
    # null instead of absent is fine too
    assert manifest.validate({**run, "delta": None, "dmu_coex": None, "x_coex": None}) == []
    m = manifest.Manifest(path=Path("x.yaml"), data=run)
    assert not m.has_coex_line and m.delta is None


@pytest.mark.parametrize("field, value", [("delta", 0.0), ("dmu_coex", 0.5), ("x_coex", 0.01), ("x_coex_error", 0.001),
                                          ("x_coex_source", "t")])
def test_manifest_without_line_refuses_line_fields(field, value):
    run = _no_line("R", "R", bulk_control="B", x_ref_source="bulk_control", z_gp=0.0, **DIS)
    errs = manifest.validate({**run, field: value})
    assert any(e.startswith(f"{field}: must be absent") for e in errs), errs


def test_manifest_without_line_needs_bulk_control_and_reason():
    iso = _no_line("R", "R", bulk_control=None, bulk_control_reason="none", x_ref_source="isotherm", x_iso=0.01,
                   x_iso_source="t", z_gp=0.0, **DIS)
    errs = manifest.validate(iso)
    assert any("needs a bulk_control" in e for e in errs) and any("isotherm is refused" in e for e in errs)
    errs = manifest.validate(_no_line("R", "R", bulk_control="B", x_ref_source="bulk_control", z_gp=0.0, **DIS)
                             | {"dmu_coex_source": "  "})
    assert any("reason" in e for e in errs)


def test_manifest_with_line_unchanged():
    run = _manifest("R", "R", bulk_control="B", x_ref_source="bulk_control", z_gp=0.0, **DIS)
    assert manifest.validate(run) == []
    assert "missing field 'delta'" in manifest.validate({k: v for k, v in run.items() if k != "delta"})
    assert any(e.startswith("delta") for e in manifest.validate({**run, "delta": 1.0}))   # consistency check stays
    assert manifest.validate({**run, "delta": None}) == ["delta: wrong type NoneType"]
    assert "none" in manifest.template()


# ------------------------------------------------------------------------------------------- Stage 3 pieces (26.3, 26.4)
def test_diagnostic_iv_without_delta():
    d4, d1 = load_definitions("D4"), load_definitions("D1")
    assert diagnostic_iv(d4, None, None) == DIAG_IV_NOT_TESTED      # D2-D4 rule "all"
    assert diagnostic_iv(d1, None, None) == ""                      # D1 rule: None counts as "not above coexistence"
    assert diagnostic_iv(d1, 0.5, None) == DIAG_IV_NOT_TESTED


def test_stage3_rows_without_line():
    rows3 = [{"quantity": "c_Bstar", "region": "", "basis": "", "ref": "", "mean": 0.011, "sem": 1e-4, "n_samples": 5},
             {"quantity": "c", "region": "B-", "basis": "", "ref": "", "mean": 0.010, "sem": 1e-4, "n_samples": 5},
             {"quantity": "c", "region": "B+", "basis": "", "ref": "", "mean": 0.012, "sem": 1e-4, "n_samples": 5}]
    par = load_definitions("D4")["cell_strain"]
    out, info = stage3_rows(rows3, None, {"x_bc": 0.01}, (0.01, 1e-4), par, not_applicable=NA)
    q = {r["quantity"]: r for r in out}
    assert "Delta_eff" not in q and "Delta_eff" not in info
    assert q["cell_offset_check"]["mean"] == pytest.approx(1.1)
    assert info["far_field_vs_coex"] == NA and np.isnan(q["far_field_vs_coex_code"]["mean"])
    # with a line: as in D3
    out, info = stage3_rows(rows3, -0.5, {"x_bc": 0.01}, (0.01, 1e-4), par, x_coex=0.02, x_coex_error=0.001)
    assert info["Delta_eff"] == pytest.approx(-0.5 + np.log(1.1)) and info["far_field_vs_coex"] == "below"


# ----------------------------------------------------------------------------------------------- end to end (26.1-26.5)
def _d4_small():
    d0 = load_definitions("D4")
    p = copy.deepcopy(d0.params)
    p["regions"]["far_field_radius"] = 30.0
    p["cell_strain"].update(band_half_width=8.0, local_half_min_radius=20.0, layer_min_distance=6.0)
    p["order_monitor"]["band"] = [8.0, 16.0]
    return dataclasses.replace(d0, params=p)


def test_cli_no_line_end_to_end(tmp_path, monkeypatch, capsys):
    import disegreg.cache as cache_mod
    from disegreg.cli import main

    snaps = {}
    steps = (1000, 2000, 3000, 4000)

    def mk(folder, maker):
        (tmp_path / folder).mkdir()
        for k, st in enumerate(steps):
            f = tmp_path / folder / f"x_quenched_step{st}.dump"
            f.write_text("")
            snaps[f.name + folder] = maker(k)

    for i, name in enumerate(("NPT", "NPT2", "NPTL")):
        mk(name, lambda k, i=i: _bulk_snapshot(10 * i + k, 0.03, True))
    mk("SBN", lambda k: _bulk_snapshot(50 + k, 0.031, False))
    for i, name in enumerate(("RUN", "RUN2", "RUN3", "RUNL", "RUNX")):
        mk(name, lambda k, i=i: strained_snapshot(seed=10 * i + k)[0])
    monkeypatch.setattr(cache_mod, "get_snapshot", lambda dump, d, **kw: snaps[Path(dump).name + Path(dump).parent.name])
    z0 = float(strained_snapshot()[5])
    n_bc, n_sb = _bulk_snapshot(0, 0.02, True).n_atoms, _bulk_snapshot(0, 0.02, False).n_atoms
    dis = {**DIS, "z_gp": z0, "x_iso": 0.016, "x_iso_source": "t"}
    ms = {"NPT": _no_line("NPT", "NPT", cell_type="bulk_control", n_atoms=n_bc),
          "NPT2": _no_line("NPT2", "NPT2", cell_type="bulk_control", n_atoms=n_bc, dmu=0.55, dmu_lammps=0.55),
          "NPTL": _manifest("NPTL", "NPTL", cell_type="bulk_control", n_atoms=n_bc),
          "SBN": _no_line("SBN", "SBN", cell_type="bulk_control_samebox", n_atoms=n_sb),
          "RUN": _no_line("RUN", "RUN", bulk_control="NPT", x_ref_source="bulk_control", **dis),
          "RUN2": _no_line("RUN2", "RUN2", bulk_control="NPT2", x_ref_source="bulk_control", dmu=0.55, dmu_lammps=0.55,
                           **dis),
          "RUN3": _no_line("RUN3", "RUN3", bulk_control="NPT", x_ref_source="bulk_control", **{**dis,
                                                                                                "start_type": "top-down"}),
          "RUNL": _manifest("RUNL", "RUNL", bulk_control="NPTL", x_ref_source="bulk_control", **dis),
          # a run without a line naming a control WITH a line: the control is not accepted (26.1)
          # ... even with an accepted same-box control, every Gamma row is then diagnostic (26.2)
          "RUNX": _no_line("RUNX", "RUNX", bulk_control="NPTL", bulk_control_samebox="SBN", x_ref_source="bulk_control",
                           **dis)}
    files = []
    for name, m in ms.items():
        assert manifest.validate(m) == [], (name, manifest.validate(m))
        f = tmp_path / f"{name}.yaml"
        f.write_text(yaml.safe_dump(m))
        files.append(str(f))
    d = _d4_small()
    dfile = tmp_path / "D4-small.yaml"
    dfile.write_text(yaml.safe_dump(d.params))
    out = tmp_path / "out"

    # D1-D3 refuse a run without a line
    d3file = tmp_path / "D3.yaml"
    d3file.write_text(yaml.safe_dump(load_definitions("D3").params))
    assert main(["analyse", files[3], "--out", str(tmp_path / "out3"), "--definitions", str(d3file),
                 "--no-proposals"]) == 1
    assert "needs definition set D4" in capsys.readouterr().out

    assert main(["analyse", *files, "--out", str(out), "--definitions", str(dfile), "--no-proposals"]) == 0

    def prov(run):
        return json.loads((out / f"{run}_stage3_D4.csv.provenance.json").read_text())

    # 26.2: x_bc primary, x_iso diagnostic; 26.3: no Delta_eff, far field flag not applicable; 26.4: bulk control
    p = prov("RUN")
    s3 = p["stage3"]
    assert s3["ref_roles"]["x_bc"] == "primary" and s3["ref_roles"]["x_iso"] == "diagnostic"
    assert "Delta_eff" not in s3 and s3["far_field_vs_coex"] == NA and s3["ref_flags"] == {}
    assert s3["diagnostic_iv"] != DIAG_IV_NOT_TESTED and p["x_bc"]["accepted"]
    rows = {(r["quantity"], r["ref"]) for r in read_table(out / "RUN_stage3_D4.csv")}
    assert ("Delta_eff", "x_bc") not in rows and ("cell_offset_check", "x_bc") in rows
    roles = {(float(r["R"]), r["ref"]): r["role"] for r in read_table(out / "RUN_gammaR_D4.csv") if r["basis"] == "r"}
    assert roles[(20.0, "x_bc")] == "headline" and roles[(20.0, "x_iso")] == "diagnostic"
    # 26.1 / 26.2: control with a line not accepted -> no primary reference, nothing headline, every ref flagged
    px = prov("RUNX")
    assert px["x_bc"]["accepted"] is False and any("coexistence line differs" in r for r in px["x_bc"]["reasons"])
    assert px["x_sb"]["accepted"] and set(px["stage3"]["ref_roles"].values()) == {"diagnostic"}
    assert set(px["stage3"]["ref_flags"]) >= {"x_sb", "c_B_half", "c_B", "x_iso", "x_bc_diagnostic"}
    assert set(px["stage3"]["ref_flags"].values()) == {d["no_coexistence_line"]["no_primary_flag"]}
    gx = [r for r in read_table(out / "RUNX_gammaR_D4.csv") if r["basis"] == "r"]   # roles only under r (as in D3)
    assert {r["role"] for r in gx} == {"diagnostic"} and {"x_sb", "c_B_half"} <= {r["ref"] for r in gx}
    # the run WITH a line is analysed exactly as under D3
    pl = prov("RUNL")["stage3"]
    assert pl["ref_roles"]["x_bc"] == "primary" and "Delta_eff" in pl and pl["far_field_vs_coex"].startswith("not tested")

    # results table: delta empty, dmu and coex_line written; headlines only where an accepted x_bc exists
    assert main(["table", str(out), "--out", str(tmp_path / "all.csv")]) == 0
    allrows = read_table(tmp_path / "all.csv")
    byrun = {r["run_id"]: r for r in allrows}
    assert byrun["RUN"]["delta"] == "" and byrun["RUN"]["coex_line"] == "none" and float(byrun["RUN2"]["dmu"]) == 0.55
    assert byrun["RUNL"]["delta"] != "" and byrun["RUNL"]["coex_line"] == "incoherent"
    head = {(r["run_id"], r["ref"]) for r in allrows if r["role"] == "headline"}
    assert head == {("RUN", "x_bc"), ("RUN2", "x_bc"), ("RUN3", "x_bc"), ("RUNL", "x_bc")}

    # 26.5 Stage 4: sets without a line ordered by dmu; delta empty, dmu / dmu_2 written; hysteresis at the same dmu
    assert main(["across", str(out), "--out", str(tmp_path / "s4.csv")]) == 0
    s4 = read_table(tmp_path / "s4.csv")
    up = [r for r in s4 if r["analysis"] == "uptake" and r["ref"] == "x_bc" and "RUN2" in r["runs"]]
    assert up and all(r["delta"] == "" and float(r["dmu"]) == 0.5 and float(r["dmu_2"]) == 0.55 for r in up)
    assert {r["runs"] for r in up} == {"RUN|RUN2"}                 # RUNX has no accepted x_bc
    hy = [r for r in s4 if r["analysis"] == "hysteresis"]
    assert {r["runs"] for r in hy} == {"RUN|RUN3", "RUNX|RUN3"} and all(r["delta"] == "" for r in hy)
    assert all(r["dmu"] != "" for r in s4)
    lrows = [r for r in s4 if r["runs"] == "RUNL"]
    assert lrows and all(float(r["delta"]) == 0.0 for r in lrows)

    # plots: delta leaves the runs without a line out (with a note), xref plots them
    assert main(["plot", "delta", str(tmp_path / "all.csv"), "--quantity", "Gamma:20:r:x_bc",
                 "--out", str(tmp_path / "pd")]) == 0
    assert "without a coexistence line left out" in capsys.readouterr().out
    assert main(["plot", "xref", str(tmp_path / "all.csv"), "--quantity", "Gamma:20:r:x_bc",
                 "--out", str(tmp_path / "px")]) == 0
    assert (tmp_path / "px.png").is_file()
    assert "left out" not in capsys.readouterr().out   # RUNX has no Gamma vs x_bc at all (only x_bc_diagnostic)
    assert main(["plot", "uptake", str(tmp_path / "s4.csv"), "--out", str(tmp_path / "pu")]) == 0
    assert "without a coexistence line left out" in capsys.readouterr().out
