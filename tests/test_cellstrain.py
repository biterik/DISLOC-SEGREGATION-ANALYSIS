"""Definition set D3 (docs/DEFINITIONS.md sections 18-25): cell strain of the single-dislocation cells. Synthetic only."""

import copy
import dataclasses

import numpy as np
import pytest
import yaml

from disegreg import cellstrain, manifest
from disegreg.cache import STRUCTURE_CODES, Snapshot
from disegreg.definitions import available, load_definitions
from disegreg.geometry import Cell
from disegreg.order import neighbour_counts, shell_pairs, solute_cluster_sizes
from disegreg.regions import REGION_CODES
from disegreg.results import gamma_role
from disegreg.stage2 import analyse_snapshot
from helpers import fcc_in_cell
from test_manifest_stage2 import demo, synthetic_snapshot

A = 3.52


# ------------------------------------------------------------------------------------------------- the definition set
def test_d3_is_d2_plus_cell_strain_sections():
    d2, d3 = load_definitions("D2"), load_definitions("D3")
    assert available() == ["D1", "D2", "D3", "D4"] and d3.label == "D3" and d3["extends"] == "D2"
    for k, v in d2.params.items():
        if k not in ("label", "status", "extends"):
            assert d3[k] == v, k                                    # every D2 parameter, value for value
    assert set(d3.params) - set(d2.params) == {"cell_strain", "reference_roles", "bulk_control_samebox", "order_monitor"}
    cs = d3["cell_strain"]
    assert cs["band_half_width"] == 20.0 and cs["symmetric_mean"] == "logit" and cs["local_half_min_radius"] == 40.0
    assert cs["delta_eff_dilute_limit"] == 0.05 and cs["coex_factor"] == 2.0
    assert d3["bulk_control_samebox"]["a_cell_tolerance"] == 1e-5 and d3["bulk_control_samebox"]["same_z_boundary"]
    assert d3["order_monitor"]["band"] == [20.0, 40.0] and d3["order_monitor"]["min_solute_2nd"] == 4
    assert d3["reference_roles"]["diagnostic"] == ["c_B"] and d3["reference_roles"]["secondary"] == ["x_sb"]
    assert "ordered_domains" not in d3.params                          # the rest of P5 stays a proposal


def test_d3_gives_every_d2_quantity_identically():
    """D3 = D2 + sections 18-25: every Stage-2 record of D2 bit-identical under D3; D3 only ADDS records."""
    snap, cell, pos, r_true, solute, z0 = synthetic_snapshot()
    recs = {}
    for label in ("D2", "D3"):
        d0 = load_definitions(label)
        params = copy.deepcopy(d0.params)
        params["regions"]["far_field_radius"] = 12.0  # synthetic cell too small for R_far = 60 A (both sets)
        d = dataclasses.replace(d0, params=params)
        res = analyse_snapshot(snap, d, A, z_gp=z0, x_ref={"x_iso": 0.008}, c_B_ref=True)
        recs[label] = {(r["quantity"], r["region"], r["basis"], r["ref"]): r["value"] for r in res.records}
    d2, d3 = recs["D2"], recs["D3"]
    assert len(d2) > 300
    for k, v in d2.items():
        assert k in d3 and (d3[k] == v or (np.isnan(v) and np.isnan(d3[k]))), k
    new = {k for k in d3 if k not in d2}
    regions_new = set(cellstrain.HALF_REGIONS) | set(cellstrain.MONITOR_REGIONS)
    for q, reg, basis, ref in new:
        assert (q in cellstrain.QUANTITIES or (q in ("N", "N_sol", "c") and reg in regions_new)
                or (q == "Gamma" and ref == "c_B_half")), (q, reg, basis, ref)


# ------------------------------------------------------------------------------------------------------- section 18
@pytest.mark.parametrize("x0, delta", [(0.02, 0.47), (0.13, 0.5), (0.2, 0.5), (0.0079, 1.2)])
def test_logit_mean_cancels_an_antisymmetric_shift_exactly(x0, delta):
    l0 = cellstrain.logit(x0)
    lo, up = cellstrain.expit(l0 - delta), cellstrain.expit(l0 + delta)
    assert cellstrain.symmetric_mean(lo, up) == pytest.approx(x0, rel=1e-12)
    assert float(cellstrain.logit(up) - cellstrain.logit(lo)) == pytest.approx(2 * delta)
    geo = cellstrain.symmetric_mean(lo, up, "geometric")
    assert geo <= x0 and abs(geo / x0 - 1) < x0 * delta ** 2   # the geometric mean: low by O(x0 delta^2), dilute limit


def test_dilute_exponential_step_gives_ln_ratio_2delta():
    """The change request's test: an imposed exp(+-delta) step; ln(c_B+/c_B-) = 2 delta, c_B* = x0 (dilute)."""
    x0, delta = 1e-4, 0.4
    lo, up = x0 * np.exp(-delta), x0 * np.exp(delta)
    assert np.log(up / lo) == pytest.approx(2 * delta)
    assert cellstrain.symmetric_mean(lo, up) == pytest.approx(x0, rel=1e-4)
    assert np.isnan(cellstrain.symmetric_mean(0.0, 0.1)) and np.isnan(cellstrain.symmetric_mean(0.1, 1.0))


def test_half_codes_leave_out_the_band():
    z = np.array([-30.0, -19.9, -20.0, 0.0, 19.9, 20.0, 30.0, 30.0, -30.0])
    codes = np.array([REGION_CODES.index(c) for c in "BBBBBBBOO"])
    hc = cellstrain.half_codes(z, 0.0, codes, 20.0)
    assert hc.tolist() == [0, -1, -1, -1, -1, 1, 1, 3, 2]   # B-: z < z_gp - w (strict), B+: z >= z_gp + w
    assert cellstrain.half_codes(z, 0.0, codes, 0.0).tolist() == [0, 0, 0, 1, 1, 1, 1, 3, 2]


# ------------------------------------------------------------------------------------------------------- section 22
def test_gamma_half_is_zero_for_uniform_halves():
    """Each half at its own far-field composition (no line excess): Gamma_half = 0, while Gamma vs one x_ref is not."""
    nl, nu, cl, cu, L = 4000, 4000, 0.01, 0.03, 100.0
    g = cellstrain.gamma_half(cl * nl, nl, cu * nu, nu, cl, cu, L)
    assert g == pytest.approx(0.0, abs=1e-12)
    x_ref = cellstrain.symmetric_mean(cl, cu)
    assert (cl * nl + cu * nu - x_ref * (nl + nu)) / L > 0.1


# ------------------------------------------------------------------------------------------------------- section 25
def _layers(counts_lower, counts_upper, spacing=2.03, z_gp=0.0, jitter=0.05, seed=1):
    rng = np.random.default_rng(seed)
    z = []
    for k, n in enumerate(counts_lower):
        z.append(z_gp - (k + 0.5) * spacing + rng.uniform(-jitter, jitter, n))
    for k, n in enumerate(counts_upper):
        z.append(z_gp + (k + 0.5) * spacing + rng.uniform(-jitter, jitter, n))
    return np.concatenate(z)


@pytest.mark.parametrize("lower, upper, expect", [(4650, 4604, "upper"), (4604, 4650, "lower"), (4650, 4650, "none")])
def test_tensile_half_from_layer_counts(lower, upper, expect):
    z = _layers([lower] * 40, [upper] * 40)
    lc = cellstrain.layer_counts(z, 0.0, np.ones(len(z), bool), A, 15.0, 0.3, 1.0)
    assert lc.tensile == expect and lc.lower == lower and lc.upper == upper
    assert lc.rel_diff == pytest.approx((lower - upper) / (0.5 * (lower + upper)))
    assert lc.n_layers_lower == lc.n_layers_upper > 20


def test_layer_counts_ignore_a_cut_outer_layer_and_need_three_layers():
    z = _layers([100] * 10 + [37], [98] * 10 + [5])       # outermost layers cut by region X: dropped
    lc = cellstrain.layer_counts(z, 0.0, np.ones(len(z), bool), A, 2.0)
    assert (lc.lower, lc.upper, lc.tensile) == (100, 98, "upper")
    z = _layers([100] * 3, [98] * 3)
    assert cellstrain.layer_counts(z, 0.0, np.ones(len(z), bool), A, 2.0).tensile == "unknown"


def test_tensile_manifest_disagreement_is_flagged():
    rec = []
    info = cellstrain.tensile_records(cellstrain.LayerCounts(100, 98, 9, 9, "upper"),
                                      lambda q, v, **k: rec.append((q, v)), b_y=-2.49, L_y=248.9, manifest_tensile="lower")
    d = dict(rec)
    assert info["tensile_half_flag"] and d["tensile_half_manifest_flag"] == 1.0 and d["tensile_half"] == 1.0
    assert d["layer_rel_diff_expected"] == pytest.approx(2.49 / 248.9) and d["b_y_sign"] == -1.0


# ------------------------------------------------------------------------------------------------------- section 24
def test_l12_nucleus_found_and_random_dilute_solution_has_none():
    cell = Cell(np.diag([8 * A, 8 * A, 8 * A]), pbc=(True, True, True))
    pos = fcc_in_cell(cell, A) + 1e-3
    s = np.round(cell.to_fractional(pos) * 8 * 2) / 2          # in units of a
    corner = np.all(np.isclose(s % 1, 0), axis=1)              # cube corners: L1_2 solute sites
    inside = np.all((s >= 1) & (s <= 4), axis=1)
    solute = corner & inside                                   # one L1_2 block of 4 x 4 x 4 solute sites
    sh = shell_pairs(cell, pos, A)
    nc = neighbour_counts(len(pos), solute, sh)
    nuc = cellstrain.l12_nuclei(solute, nc, sh)
    assert nuc.big.sum() == 1 and nuc.size[nuc.big][0] >= 8   # the interior of the block is ordered
    rng = np.random.default_rng(3)
    sol2 = rng.random(len(pos)) < 0.02
    nc2 = neighbour_counts(len(pos), sol2, sh)
    assert cellstrain.l12_nuclei(sol2, nc2, sh).big.sum() == 0


def test_monitor_codes_and_records():
    z = np.array([-50.0, -30.0, -25.0, 25.0, 30.0, 50.0, 0.0, 39.9, 40.0])
    codes = np.array([REGION_CODES.index(c) for c in "BTTTTBCTT"])
    mc = cellstrain.monitor_codes(z, 0.0, codes, np.zeros(9, bool), 20.0, [20.0, 40.0])
    assert mc.tolist() == [0, 2, 2, 3, 3, 1, -1, 3, -1]


# ------------------------------------------------------------------------------------------------ Stage 2 end to end
def strained_snapshot(seed=0, b=2.49):
    """Cubic fcc slab with one straight 'Shockley line' in the middle (z0); the UPPER half lacks a slab of width b along Y
    (fewer atoms per layer: tensile); solute lower half 1 %, upper half 3 %, core all solute."""
    cell = Cell(np.diag([4 * A, 20 * A, 40 * A]), pbc=(True, True, False))
    pos = (fcc_in_cell(cell, A) + 1e-3).astype(np.float32).astype(float)
    z0 = 20 * A + 0.9                                          # between two (001) layers
    y0 = 10 * A + 0.3
    pos = pos[~((pos[:, 2] > z0) & (pos[:, 1] < b))]           # the missing slab of the upper half
    dy = pos[:, 1] - y0
    dy -= cell.H[1, 1] * np.round(dy / cell.H[1, 1])
    r = np.hypot(dy, pos[:, 2] - z0)
    acna = np.full(len(pos), STRUCTURE_CODES["fcc"], np.int8)
    acna[r < 3] = STRUCTURE_CODES["other"]
    rng = np.random.default_rng(seed)
    p = np.where(pos[:, 2] < z0, 0.01, 0.03)
    types = np.where((r < 5) | (rng.random(len(pos)) < p), 2, 1).astype(np.int8)
    line = np.array([[0.0, y0, z0], [cell.line_length, y0, z0]])
    snap = Snapshot(
        positions=pos.astype(np.float32), types=types, cell_matrix=np.column_stack([cell.H, cell.origin]),
        pbc=np.array(cell.pbc), acna=acna, ptm=acna.copy(), seg_points=line, seg_offsets=np.array([0, 2]),
        seg_true_b=np.array([[1 / 6, 1 / 6, -1 / 3]]), seg_spatial_b=np.zeros((1, 3)),
        seg_length=np.array([cell.line_length]), seg_family=np.array(["1/6<112>"]), seg_cluster=np.array([1]),
        seg_infinite=np.array([True]), seg_loop=np.array([False]))
    return snap, cell, pos, r, types == 2, z0


def _d3_small():
    d0 = load_definitions("D3")
    p = copy.deepcopy(d0.params)
    p["regions"]["far_field_radius"] = 30.0
    p["cell_strain"].update(band_half_width=8.0, local_half_min_radius=20.0, layer_min_distance=6.0)
    p["order_monitor"]["band"] = [8.0, 16.0]
    return dataclasses.replace(d0, params=p)


def test_stage2_d3_end_to_end_against_brute_force():
    snap, cell, pos, r, solute, z0 = strained_snapshot()
    d = _d3_small()
    res = analyse_snapshot(snap, d, A, z_gp=z0, x_ref={"x_iso": 0.02}, c_B_ref=True, manifest_tensile="upper")
    z = pos[:, 2]
    interior = (z - z.min() >= 15) & (z.max() - z >= 15)
    far = interior & (r >= 30) & (snap.acna == STRUCTURE_CODES["fcc"])
    lo, up = far & (z < z0 - 8), far & (z >= z0 + 8)
    c_lo, c_up = solute[lo].mean(), solute[up].mean()
    assert res.value("N", region="B-") == lo.sum() and res.value("N", region="B+") == up.sum()
    assert res.value("c", region="B-") == pytest.approx(c_lo) and res.value("c", region="B+") == pytest.approx(c_up)
    assert res.value("half_ratio_B") == pytest.approx(c_up / c_lo)
    assert res.value("c_Bstar") == pytest.approx(cellstrain.symmetric_mean(c_lo, c_up))
    assert c_lo < res.value("c_Bstar") < c_up
    # Gamma vs the local half (no band), R >= 20 here
    L = cell.line_length
    for R in (20, 25, 30):
        m = interior & (r < R)
        ml, mu = m & (z < z0), m & (z >= z0)
        g = ((m & solute).sum() - c_lo * ml.sum() - c_up * mu.sum()) / L
        assert res.value("Gamma", region=f"{R}", basis="r", ref="c_B_half") == pytest.approx(g)
    with pytest.raises(KeyError):
        res.value("Gamma", region="15", basis="r", ref="c_B_half")      # only R >= local_half_min_radius
    # tensile half: the upper half lacks the slab
    assert res.info["tensile_half"] == "upper" and res.value("tensile_half") == 1.0
    assert res.value("layer_count_lower") > res.value("layer_count_upper")
    assert res.value("tensile_half_manifest_flag") == 0.0
    # order monitor: sub-region counts
    g_up = interior & (z - z0 >= 8) & (z - z0 < 16)
    assert res.value("N", region="G+") == g_up.sum()
    assert res.value("monitor_n_nuclei", region="B+") == 0


# ---------------------------------------------------------------------------------------- Stage 3 / roles / manifest
def _s3(q, mean, sem=0.0, region=""):
    return {"quantity": q, "region": region, "basis": "", "ref": "", "mean": mean, "sem": sem, "n_samples": 5}


def test_delta_eff_and_offset_check():
    d = load_definitions("D3")
    rows3 = [_s3("c_Bstar", 0.0209, 0.0004), _s3("c", 0.0130, 0.0003, "B-"), _s3("c", 0.0334, 0.0005, "B+")]
    out, info = cellstrain.stage3_rows(rows3, -0.25, {"x_bc": 0.0152, "x_iso": 0.0141, "c_B": 0.02}, (0.0152, 0.0002),
                                       d["cell_strain"], x_coex=0.0175, x_coex_error=0.0005)
    by = {(r["quantity"], r["ref"]): r for r in out}
    assert by[("Delta_eff", "x_bc")]["mean"] == pytest.approx(-0.25 + np.log(0.0209 / 0.0152))
    assert by[("Delta_eff_nondilute", "x_bc")]["mean"] == 0.0
    assert by[("cell_offset_check", "x_bc")]["mean"] == pytest.approx(0.0209 / 0.0152)
    assert ("cell_offset_check", "c_B") not in by and ("cell_offset_check", "x_iso") in by
    assert info["far_field_vs_coex"] == "ABOVE" and info["far_field_vs_coex_half"] == "B+"
    _, info2 = cellstrain.stage3_rows(rows3, -0.25, {}, None, d["cell_strain"], x_coex=0.0334, x_coex_error=0.001)
    assert info2["far_field_vs_coex"] == "within uncertainty" and "Delta_eff" not in info2
    _, info3 = cellstrain.stage3_rows(rows3, -0.25, {}, None, d["cell_strain"], x_coex=0.05, x_coex_error=0.001)
    assert info3["far_field_vs_coex"] == "below"
    _, info4 = cellstrain.stage3_rows(rows3, -0.25, {}, None, d["cell_strain"])
    assert info4["far_field_vs_coex"].startswith("not tested")
    rows_nd = [_s3("c_Bstar", 0.13, 0.001)]
    out_nd, _ = cellstrain.stage3_rows(rows_nd, -0.1, {}, (0.12, 0.001), d["cell_strain"])
    assert {(r["quantity"]): r["mean"] for r in out_nd}["Delta_eff_nondilute"] == 1.0


def test_reference_roles_and_gamma_roles():
    rp = load_definitions("D3")["reference_roles"]
    roles = cellstrain.reference_roles({"x_bc": 1, "x_iso": 1, "c_B": 1, "x_sb": 1}, True, rp)
    assert roles == {"x_bc": "primary", "x_iso": "diagnostic", "c_B": "diagnostic", "x_sb": "reference_check",
                     "c_B_half": "half_variant"}
    roles = cellstrain.reference_roles({"x_iso": 1, "c_B": 1, "x_bc_diagnostic": 1}, False, rp)
    assert roles["x_iso"] == "primary" and roles["c_B"] == "diagnostic" and roles["x_bc_diagnostic"] == "diagnostic"
    assert gamma_role("Gamma", "20", "r", 20, 40, "x_iso", roles) == "headline"
    assert gamma_role("Gamma", "40", "r", 20, 40, "x_iso", roles) == "check"
    assert gamma_role("Gamma", "20", "r", 20, 40, "c_B", roles) == "diagnostic"
    assert gamma_role("Gamma", "40", "r", 20, 40, "c_B_half", roles) == "half_variant"
    assert gamma_role("Gamma", "20", "r", 20, 40, "c_B") == "headline"          # D1/D2 tables: unchanged


def test_samebox_check():
    from disegreg.cli import samebox_check

    d = load_definitions("D3")
    run = {"a_cell": 3.53, "z_boundary": "fixed", "dmu": -3.017, "temperature": 300,
           "swap_attempts_per_atom_per_step": 0.01}
    info = {"n_atoms": 570720, "last_md_step": 3_200_000, "swap_attempts_per_atom_per_step": 0.01, "dmu": -3.017,
            "temperature": 300, "a_cell": 3.53, "z_boundary": "fixed", "cell_type": "bulk_control_samebox",
            "enough_solute": True, "n_solute": 3000, "min_solute": 100}
    ok = samebox_check(dict(info), 900_000, 3_050_000, d, run)
    assert ok["accepted"] and not ok["reasons"]                     # smaller than the run's cell: no matter
    bad = samebox_check({**info, "a_cell": 3.5301}, 500_000, 3_050_000, d, run)
    assert not bad["accepted"] and "a_cell differs" in bad["reasons"][0]
    assert samebox_check({**info, "a_cell": 3.530005}, 500_000, 3_050_000, d, run)["accepted"]
    bad = samebox_check({**info, "z_boundary": "free"}, 500_000, 3_050_000, d, run)
    assert not bad["accepted"] and any("z_boundary" in r for r in bad["reasons"])
    bad = samebox_check({**info, "last_md_step": 1_000_000}, 500_000, 3_050_000, d, run)
    assert not bad["accepted"] and any("too short" in r for r in bad["reasons"])
    bad = samebox_check({**info, "enough_solute": False, "n_solute": 9}, 500_000, 3_050_000, d, run)
    assert not bad["accepted"]


def test_manifest_fields_of_d3():
    m = demo()
    m.update(x_coex=0.0175, x_coex_error=0.0005, x_coex_source="POTENTIAL-AUDIT t10", tensile_half="upper")
    assert manifest.validate(m) == []
    assert any("x_coex_source" in e for e in manifest.validate({**demo(), "x_coex": 0.02}))
    assert any("tensile_half" in e for e in manifest.validate({**demo(), "tensile_half": "top"}))
    m2 = {**demo(), "bulk_control_samebox": "full_d0box", "swap_attempts_per_atom_per_step": 0.01}
    assert manifest.validate(m2) == []
    sb = {k: v for k, v in demo().items() if k not in ("character", "frame", "frame_source", "z_gp", "z_gp_source",
                                                         "x_ref_source", "start_type", "bulk_control_reason")}
    sb.update(cell_type="bulk_control_samebox", n_atoms=570720, swap_attempts_per_atom_per_step=0.01)
    assert manifest.validate(sb) == []
    assert manifest.Manifest(path=None, data=sb).is_bulk_control


# --------------------------------------------------------------------- command line end to end (no OVITO: patched cache)
def _bulk_snapshot(seed, x, pbc_z):
    cell = Cell(np.diag([10 * A, 10 * A, (12 if pbc_z else 24) * A]), pbc=(True, True, pbc_z))
    pos = (fcc_in_cell(cell, A) + 1e-3).astype(np.float32)
    types = np.where(np.random.default_rng(seed).random(len(pos)) < x, 2, 1).astype(np.int8)
    acna = np.full(len(pos), STRUCTURE_CODES["fcc"], np.int8)
    e = np.zeros((0, 3))
    return Snapshot(positions=pos, types=types, cell_matrix=np.column_stack([cell.H, cell.origin]),
                    pbc=np.array(cell.pbc), acna=acna, ptm=acna.copy(), seg_points=e, seg_offsets=np.array([0]),
                    seg_true_b=e, seg_spatial_b=e, seg_length=np.zeros(0), seg_family=np.array([], dtype=str),
                    seg_cluster=np.zeros(0, int), seg_infinite=np.zeros(0, bool), seg_loop=np.zeros(0, bool))


def _manifest(run_id, folder, **kw):
    m = {"schema_version": 1, "project": "PROJ", "run_id": run_id, "potential": "none", "host_element": "Ni",
         "solute_element": "Au", "a_cell": A, "a_cell_source": "t", "temperature": 300, "dmu": 0.5, "dmu_lammps": 0.5,
         "dmu_lammps_sign": 1, "dmu_coex": 0.5, "coex_line": "incoherent", "dmu_coex_source": "t", "delta": 0.0,
         "dumps": f"{folder}/*_quenched_step*.dump", "quenched": True, "z_boundary": "fixed",
         "swap_attempts_per_atom_per_step": 0.01}
    m.update(kw)
    return m


def test_cli_d3_end_to_end(tmp_path, monkeypatch):
    import disegreg.cache as cache_mod
    from disegreg.cli import main
    from disegreg.results import read_table

    snaps = {}
    def mk(folder, steps, maker):
        (tmp_path / folder).mkdir()
        for k, st in enumerate(steps):
            f = tmp_path / folder / f"x_quenched_step{st}.dump"
            f.write_text("")
            snaps[f.name + folder] = maker(k)
    steps = (1000, 2000, 3000, 4000)
    mk("NPT", steps, lambda k: _bulk_snapshot(10 + k, 0.03, True))
    mk("SB", steps, lambda k: _bulk_snapshot(20 + k, 0.031, False))
    mk("RUN", steps, lambda k: strained_snapshot(seed=k)[0])
    mk("RUN0", steps, lambda k: strained_snapshot(seed=10 + k)[0])
    monkeypatch.setattr(cache_mod, "get_snapshot",
                        lambda dump, d, **kw: snaps[__import__("pathlib").Path(dump).name
                                                    + __import__("pathlib").Path(dump).parent.name])
    z0 = strained_snapshot()[5]
    n_npt, n_sb = _bulk_snapshot(0, 0.02, True).n_atoms, _bulk_snapshot(0, 0.02, False).n_atoms
    dis = dict(character="d90", frame={"X": [1, -1, 0], "Y": [1, 1, -2], "Z": [1, 1, 1]}, frame_source="t",
               z_gp=float(z0), z_gp_source="t", start_type="bottom-up", x_iso=0.016, x_iso_source="t",
               x_coex=0.025, x_coex_error=0.001, x_coex_source="t", tensile_half="upper")
    files = []
    for name, m in (("NPT", _manifest("NPT", "NPT", cell_type="bulk_control", n_atoms=n_npt)),
                    ("SB", _manifest("SB", "SB", cell_type="bulk_control_samebox", n_atoms=n_sb)),
                    ("RUN", _manifest("RUN", "RUN", bulk_control="NPT", bulk_control_samebox="SB",
                                      x_ref_source="bulk_control", **dis)),
                    ("RUN0", _manifest("RUN0", "RUN0", bulk_control=None, bulk_control_reason="none",
                                       x_ref_source="isotherm", **dis))):
        assert manifest.validate(m) == [], (name, manifest.validate(m))
        f = tmp_path / f"{name}.yaml"
        f.write_text(yaml.safe_dump(m))
        files.append(str(f))
    d = _d3_small()
    dfile = tmp_path / "D3-small.yaml"
    dfile.write_text(yaml.safe_dump(d.params))
    out = tmp_path / "out"
    assert main(["analyse", *files, "--out", str(out), "--definitions", str(dfile), "--no-proposals"]) == 0

    import json
    prov = json.loads((out / "RUN_stage3_D3.csv.provenance.json").read_text())
    s3 = prov["stage3"]
    assert s3["ref_roles"] == {"x_bc": "primary", "x_iso": "diagnostic", "c_B": "diagnostic",
                               "x_sb": "reference_check", "c_B_half": "half_variant"}
    assert prov["x_sb"]["accepted"] and s3["tensile_half"] == "upper"
    rows = {(r["quantity"], r["region"], r["basis"], r["ref"]): r for r in read_table(out / "RUN_stage3_D3.csv")}
    x_bc = prov["x_bc"]["value"]
    cstar = rows[("c_Bstar", "", "", "")]["mean"]
    assert rows[("Delta_eff", "", "", "x_bc")]["mean"] == pytest.approx(np.log(cstar / x_bc))
    assert rows[("cell_offset_check", "", "", "x_sb")]["mean"] == pytest.approx(cstar / prov["x_sb"]["value"])
    assert s3["far_field_vs_coex"] in ("below", "within uncertainty", "ABOVE") and s3["far_field_vs_coex_half"] == "B+"
    roles = {(float(r["R"]), r["ref"]): r["role"] for r in read_table(out / "RUN_gammaR_D3.csv") if r["basis"] == "r"}
    assert roles[(20.0, "x_bc")] == "headline" and roles[(20.0, "c_B")] == "diagnostic"
    assert roles[(20.0, "x_iso")] == "diagnostic" and roles[(20.0, "x_sb")] == "reference_check"
    assert roles[(20.0, "c_B_half")] == "half_variant" and (15.0, "c_B_half") not in roles
    # run without a bulk control: x_iso primary, flagged as a short-isotherm reference
    s3b = json.loads((out / "RUN0_stage3_D3.csv.provenance.json").read_text())["stage3"]
    assert s3b["ref_roles"]["x_iso"] == "primary" and "short-isotherm" in s3b["ref_flags"]["x_iso"]
    assert "Delta_eff" not in s3b
    # results table: the D3 columns
    assert main(["table", str(out), "--out", str(tmp_path / "all.csv")]) == 0
    allrows = read_table(tmp_path / "all.csv")
    head = [r for r in allrows if r["role"] == "headline"]
    assert {(r["run_id"], r["ref"]) for r in head} == {("RUN", "x_bc"), ("RUN0", "x_iso")}
    assert all("short-isotherm" in r["ref_flag"] for r in head if r["run_id"] == "RUN0")
    assert {r["tensile_half"] for r in allrows if r["run_id"] in ("RUN", "RUN0")} == {"upper"}
    # Stage 4: the same-box control is no Stage-4 reference; rows vs c_B carry role "diagnostic"
    assert main(["across", str(out), "--out", str(tmp_path / "s4.csv")]) == 0
    s4 = read_table(tmp_path / "s4.csv")
    assert not any(r["ref"] == "x_sb" for r in s4)
    assert all(r["role"] == "diagnostic" for r in s4 if r["ref"] == "c_B")
