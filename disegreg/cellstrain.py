"""Cell strain of the single-dislocation cells (definition set D3, docs/DEFINITIONS.md sections 18-25). Pure numpy/scipy.

The cells are periodic along the glide direction Y with the average period of the two half crystals, so the half that
lacks one b_e-thick slab is stretched by ~ +b_e/(2 L_y) and the other compressed (b_e = edge component of b). A solute
partitions between the halves; the far field is no longer one clean reference composition. This module adds, per
snapshot:

    18  per-half far field B-, B+ (and O-, O+) without the band |z - z_gp| < w; half ratio, ln ratio, logit difference;
        the symmetric far field c_B* with logit(c_B*) = [logit(c_B-) + logit(c_B+)] / 2
    22  per-half counts inside R and Gamma_half(R) for R >= 40 A (each atom against its own half's far field)
    24  per-half order monitor (B-, B+, bands G-, G+): solute neighbours per solute, largest cluster, L1_2-like nuclei
    25  which half is tensile, from the atom counts per (111) layer (the half that lacks the slab has fewer)

Stage-3 quantities of one run (sections 19-21, 23) are in ``stage3_rows``; the half definitions are "lower" (z < z_gp)
and "upper" (z >= z_gp) throughout.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from .regions import REGION_CODES

HALF_REGIONS = ("B-", "B+", "O-", "O+")
MONITOR_REGIONS = ("B-", "B+", "G-", "G+")
SHORT_ISOTHERM_FLAG_DEFAULT = "short-isotherm reference (bias near coexistence, D3 section 19)"
# quantities that exist from definition set D3 on (results.DEFINED_SINCE)
QUANTITIES = ("half_ratio_B", "half_ln_ratio_B", "half_logit_diff_B", "c_Bstar", "N_inside_lower", "N_inside_upper",
              "N_sol_inside_lower", "N_sol_inside_upper", "monitor_s1_per_solute", "monitor_s2_per_solute",
              "monitor_cluster_max_size", "monitor_n_nuclei", "monitor_frac_ordered", "layer_count_lower",
              "layer_count_upper", "layer_rel_diff", "layer_rel_diff_expected", "b_y_sign", "tensile_half",
              "tensile_half_manifest_flag", "cell_offset_check", "Delta_eff", "Delta_eff_nondilute",
              "far_field_vs_coex_code")


# ------------------------------------------------------------------------------------------------------------- logit
def logit(x):
    x = np.asarray(x, dtype=float)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where((x > 0) & (x < 1), np.log(x / (1.0 - x)), np.nan)


def expit(y):
    return 1.0 / (1.0 + np.exp(-np.asarray(y, dtype=float)))


def symmetric_mean(c_lower, c_upper, kind: str = "logit") -> float:
    """c_B*: logit mean (D3 section 18) or, for comparison, the geometric mean. NaN if either is 0 or 1."""
    a, b = float(c_lower), float(c_upper)
    if not (0 < a < 1 and 0 < b < 1):
        return float("nan")
    if kind == "geometric":
        return float(np.sqrt(a * b))
    if kind != "logit":
        raise ValueError(f"unknown symmetric mean {kind!r}")
    return float(expit(0.5 * (logit(a) + logit(b))))


# ------------------------------------------------------------------------------------------- 18: per-half far field
def half_codes(z, z_gp: float, codes, band_half_width: float) -> np.ndarray:
    """Per-atom label index into HALF_REGIONS (B-, B+, O-, O+), -1 for every other atom (not B/O, or inside the band)."""
    z = np.asarray(z, dtype=float)
    codes = np.asarray(codes)
    out = np.full(len(z), -1, dtype=np.int8)
    lo, up = z < z_gp - band_half_width, z >= z_gp + band_half_width
    for k, (reg, side) in enumerate((("B", lo), ("B", up), ("O", lo), ("O", up))):
        out[(codes == REGION_CODES.index(reg)) & side] = k
    return out


def concentration(ns, n) -> float:
    return float(ns) / float(n) if n > 0 else float("nan")


def half_records(z, z_gp, codes, solute, params: dict, add) -> dict:
    """Section 18 records; returns {label: c} for B-, B+, O-, O+ and c_Bstar."""
    hc = half_codes(z, z_gp, codes, float(params["band_half_width"]))
    solute = np.asarray(solute, bool)
    out = {}
    for k, lab in enumerate(HALF_REGIONS):
        m = hc == k
        n, ns = int(m.sum()), int((m & solute).sum())
        add("N", n, region=lab)
        add("N_sol", ns, region=lab)
        out[lab] = concentration(ns, n)
        add("c", out[lab], region=lab)
    lo, up = out["B-"], out["B+"]
    with np.errstate(invalid="ignore", divide="ignore"):
        ratio = up / lo if lo > 0 else float("nan")
    add("half_ratio_B", ratio)
    add("half_ln_ratio_B", float(np.log(ratio)) if ratio > 0 else float("nan"))
    add("half_logit_diff_B", float(logit(up) - logit(lo)))
    out["c_Bstar"] = symmetric_mean(lo, up, params.get("symmetric_mean", "logit"))
    add("c_Bstar", out["c_Bstar"])
    return out


# ------------------------------------------------------------------------------------- 22: Gamma vs the local half
def inside_half_counts(z, z_gp, solute, r, interior, radii):
    """Per half (lower z < z_gp, upper z >= z_gp, no band): interior atoms and solute atoms with r < R for every R."""
    z = np.asarray(z, float)
    out = {}
    for side, m in (("lower", z < z_gp), ("upper", z >= z_gp)):
        sel = m & interior
        d = np.sort(np.asarray(r, float)[sel])
        ds = np.sort(np.asarray(r, float)[sel & solute])
        out[side] = (np.searchsorted(d, radii, side="left").astype(np.int64),
                     np.searchsorted(ds, radii, side="left").astype(np.int64))
    return out


def gamma_half(nsol_lower, n_lower, nsol_upper, n_upper, c_lower, c_upper, L_x) -> float:
    """[N_sol - c_B- N_lower - c_B+ N_upper] / L_x (D3 section 22)."""
    return float((nsol_lower + nsol_upper - c_lower * n_lower - c_upper * n_upper) / L_x)


def gamma_half_records(z, z_gp, solute, r_by_basis: dict, interior, radii, c_lower, c_upper, L_x,
                       min_radius: float, add) -> None:
    radii = np.asarray(sorted(set(float(x) for x in radii)), dtype=float)
    for basis, r in r_by_basis.items():
        cnt = inside_half_counts(z, z_gp, solute, r, interior, radii)
        (nl, nsl), (nu, nsu) = cnt["lower"], cnt["upper"]
        for k, R in enumerate(radii):
            reg = f"{R:g}"
            add("N_inside_lower", nl[k], region=reg, basis=basis)
            add("N_sol_inside_lower", nsl[k], region=reg, basis=basis)
            add("N_inside_upper", nu[k], region=reg, basis=basis)
            add("N_sol_inside_upper", nsu[k], region=reg, basis=basis)
            if R >= min_radius - 1e-9:
                g = (gamma_half(nsl[k], nl[k], nsu[k], nu[k], c_lower, c_upper, L_x)
                     if np.isfinite(c_lower) and np.isfinite(c_upper) else float("nan"))
                add("Gamma", g, region=reg, basis=basis, ref="c_B_half")


# ------------------------------------------------------------------------------------- 24: per-half order monitor
def monitor_codes(z, z_gp, codes, excluded, band_half_width: float, band) -> np.ndarray:
    """Index into MONITOR_REGIONS (B-, B+, G-, G+) per atom, -1 elsewhere. G: band[0] <= |z - z_gp| < band[1], interior."""
    z = np.asarray(z, float)
    hc = half_codes(z, z_gp, codes, band_half_width)
    out = np.full(len(z), -1, dtype=np.int8)
    out[hc == 0] = 0
    out[hc == 1] = 1
    dz = z - z_gp
    g = (np.abs(dz) >= band[0]) & (np.abs(dz) < band[1]) & ~np.asarray(excluded, bool)
    out[g & (dz < 0)] = 2
    out[g & (dz >= 0)] = 3
    return out


@dataclass
class Nuclei:
    ordered: np.ndarray      # (N,) bool
    label: np.ndarray        # (N,) nucleus index of every ordered atom (also of groups smaller than the minimum), -1 otherwise
    size: np.ndarray         # (n_groups,) ordered atoms per group
    big: np.ndarray          # (n_groups,) size >= min_size


def l12_nuclei(solute, neighbour_counts, shells, max_solute_1st=0, min_solute_2nd=4, min_size=4) -> Nuclei:
    """Ordered solute atoms (<= max_solute_1st solute 1st, >= min_solute_2nd solute 2nd neighbours) connected by 2nd-shell
    bonds; groups of >= min_size are L1_2-like nuclei (D3 section 24 = the core of [PROPOSAL v0.2] P5, no border)."""
    n1, s1, n2, s2 = neighbour_counts
    ordered = np.asarray(solute, bool) & (s1 <= max_solute_1st) & (s2 >= min_solute_2nd)
    n = len(ordered)
    label = np.full(n, -1, dtype=np.int64)
    idx = np.nonzero(ordered)[0]
    if len(idx) == 0:
        e = np.empty(0, np.int64)
        return Nuclei(ordered, label, e, e.astype(bool))
    m = (shells.shell == 2) & ordered[shells.i] & ordered[shells.j]
    local = np.full(n, -1, dtype=np.int64)
    local[idx] = np.arange(len(idx))
    g = coo_matrix((np.ones(int(m.sum()), np.int8), (local[shells.i[m]], local[shells.j[m]])), shape=(len(idx),) * 2)
    ng, lab = connected_components(g, directed=False)
    label[idx] = lab
    size = np.bincount(lab, minlength=ng)
    return Nuclei(ordered, label, size, size >= min_size)


def monitor_records(mcodes, solute, neighbour_counts, cluster_size, nuclei: Nuclei, add) -> None:
    solute = np.asarray(solute, bool)
    n1, s1, n2, s2 = neighbour_counts
    nreg = len(MONITOR_REGIONS)
    # region of each nucleus: majority of its atoms over (outside = nreg, sub-regions 0..nreg-1); ties -> lower index
    ng = len(nuclei.size)
    nreg_of = np.full(ng, nreg, dtype=np.int64)
    if ng:
        idx = np.nonzero(nuclei.ordered)[0]
        mc = np.where(mcodes[idx] >= 0, mcodes[idx], nreg)
        hist = np.zeros((ng, nreg + 1), dtype=np.int64)
        np.add.at(hist, (nuclei.label[idx], mc), 1)
        nreg_of = np.argmax(hist, axis=1)
    for k, lab in enumerate(MONITOR_REGIONS):
        m = mcodes == k
        ms = m & solute
        n, ns = int(m.sum()), int(ms.sum())
        if lab not in HALF_REGIONS:   # N, N_sol, c of B- and B+ are written by half_records (section 18)
            add("N", n, region=lab)
            add("N_sol", ns, region=lab)
            add("c", concentration(ns, n), region=lab)
        add("monitor_s1_per_solute", float(s1[ms].mean()) if ns else float("nan"), region=lab)
        add("monitor_s2_per_solute", float(s2[ms].mean()) if ns else float("nan"), region=lab)
        add("monitor_cluster_max_size", int(cluster_size[ms].max()) if ns else 0, region=lab)
        add("monitor_n_nuclei", int((nuclei.big & (nreg_of == k)).sum()) if ng else 0, region=lab)
        add("monitor_frac_ordered", float((nuclei.ordered & m).sum()) / ns if ns else float("nan"), region=lab)


# ------------------------------------------------------------------------------------------- 25: tensile half
@dataclass
class LayerCounts:
    lower: float             # median atoms per (111) layer, lower half (NaN if < 3 usable layers)
    upper: float
    n_layers_lower: int
    n_layers_upper: int
    tensile: str             # "upper" | "lower" | "none" | "unknown"

    @property
    def rel_diff(self) -> float:
        m = 0.5 * (self.lower + self.upper)
        return (self.lower - self.upper) / m if np.isfinite(m) and m > 0 else float("nan")

    @property
    def code(self) -> float:
        return {"upper": 1.0, "lower": -1.0, "none": 0.0}.get(self.tensile, float("nan"))


def _layer_sizes(zs, gap: float) -> np.ndarray:
    if len(zs) == 0:
        return np.empty(0, np.int64)
    zs = np.sort(zs)
    breaks = np.nonzero(np.diff(zs) > gap)[0]
    edges = np.concatenate([[0], breaks + 1, [len(zs)]])
    return np.diff(edges)


def layer_counts(z, z_gp, interior, a_cell: float, min_distance: float = 15.0, gap_fraction: float = 0.3,
                 min_difference: float = 1.0) -> LayerCounts:
    """Median atom count per (111) layer in each half (D3 section 25). Layers from the sorted z of the interior atoms with
    |z - z_gp| > min_distance, a new layer at every gap > gap_fraction x a/sqrt(3); the outermost layer of each half's list
    (next to the excluded region) is dropped; at least 3 layers per half are needed."""
    z = np.asarray(z, float)
    gap = gap_fraction * a_cell / np.sqrt(3.0)
    med, nl = {}, {}
    for side, m in (("lower", z < z_gp - min_distance), ("upper", z >= z_gp + min_distance)):
        sizes = _layer_sizes(z[m & np.asarray(interior, bool)], gap)
        sizes = sizes[1:] if side == "lower" else sizes[:-1]   # drop the layer next to region X
        nl[side] = len(sizes)
        med[side] = float(np.median(sizes)) if len(sizes) >= 3 else float("nan")
    lo, up = med["lower"], med["upper"]
    if not (np.isfinite(lo) and np.isfinite(up)):
        t = "unknown"
    elif abs(lo - up) < min_difference:
        t = "none"
    else:
        t = "upper" if up < lo else "lower"
    return LayerCounts(lower=lo, upper=up, n_layers_lower=nl["lower"], n_layers_upper=nl["upper"], tensile=t)


def tensile_records(lc: LayerCounts, add, b_y: float | None = None, L_y: float | None = None,
                    manifest_tensile: str | None = None) -> dict:
    add("layer_count_lower", lc.lower)
    add("layer_count_upper", lc.upper)
    add("layer_rel_diff", lc.rel_diff)
    add("tensile_half", lc.code)
    info = {"tensile_half": lc.tensile, "tensile_half_source": "layer counts (D3 section 25)",
            "layer_count_lower": lc.lower, "layer_count_upper": lc.upper,
            "n_layers_lower": lc.n_layers_lower, "n_layers_upper": lc.n_layers_upper}
    if b_y is not None and L_y:
        add("layer_rel_diff_expected", abs(b_y) / L_y)
        add("b_y_sign", float(np.sign(round(b_y, 6))))
        info.update(b_y_sim=b_y, b_y_over_L_y=abs(b_y) / L_y)
    if manifest_tensile:
        bad = lc.tensile in ("upper", "lower", "none") and manifest_tensile != lc.tensile
        add("tensile_half_manifest_flag", float(bad))
        info.update(tensile_half_manifest=manifest_tensile, tensile_half_flag=bool(bad))
    return info


# ----------------------------------------------------------------------------------- Stage 3 of one run (19-21, 23)
def _row(rows3, q, region="", basis="", ref=""):
    return next((r for r in rows3 if r["quantity"] == q and r["region"] == region and r["basis"] == basis
                 and r["ref"] == ref), None)


def _derived(q, value, sem, ref="", region="", n=0) -> dict:
    return {"quantity": q, "region": region, "basis": "", "ref": ref, "mean": float(value), "sem": float(sem),
            "n_samples": int(n), "sem_plateau": True, "change": float("nan"), "change_se": float("nan"), "flat": True,
            "flat_rev3_sem": True, "t_first": float("nan"), "t_last": float("nan")}


def far_field_vs_coex(rows3, x_coex, x_coex_error, factor: float = 2.0):
    """(verdict, code, c, sigma, half): the larger window-mean half concentration vs x_coex (D3 section 23)."""
    if x_coex is None:
        return "not tested (no x_coex in the manifest)", float("nan"), float("nan"), float("nan"), ""
    cand = [(r["mean"], r["sem"], lab) for lab in ("B-", "B+") if (r := _row(rows3, "c", lab)) is not None
            and np.isfinite(r["mean"])]
    if not cand:
        return "not tested (no per-half far field)", float("nan"), float("nan"), float("nan"), ""
    c, s, lab = max(cand)
    s = 0.0 if not np.isfinite(s) else s
    sig = float(np.hypot(s, float(x_coex_error or 0.0)))
    if c > float(x_coex) + factor * sig:
        return "ABOVE", 1.0, c, sig, lab
    if c < float(x_coex) - factor * sig:
        return "below", -1.0, c, sig, lab
    return "within uncertainty", 0.0, c, sig, lab


def stage3_rows(rows3, delta: float | None, refs: dict, x_bc: tuple | None, params: dict, x_coex=None, x_coex_error=None,
                not_applicable: str | None = None):
    """Run-level D3 quantities from the Stage-3 window means. ``refs``: {label: x_ref value} of the run (the x_ref rows),
    ``x_bc``: (value, sem) of an ACCEPTED stress-free bulk control or None. Returns (rows, info).
    ``not_applicable``: text for a run WITHOUT a coexistence line (D4 section 26; ``delta`` None): no Delta_eff, and the
    far-field flag of section 23 reads this text (code NaN)."""
    out, info = [], {}
    cs = _row(rows3, "c_Bstar")
    n = cs["n_samples"] if cs else 0
    cstar, sstar = (cs["mean"], cs["sem"]) if cs else (float("nan"), float("nan"))
    for lab, xr in refs.items():   # 19: uniform cell-offset check c_B* / x_ref, for every reference except c_B itself
        if lab == "c_B" or not xr or not np.isfinite(xr):
            continue
        out.append(_derived("cell_offset_check", cstar / xr, abs(sstar / xr) if np.isfinite(sstar) else float("nan"),
                            ref=lab, n=n))
    if delta is not None and x_bc is not None and np.isfinite(cstar) and cstar > 0:   # 21: Delta_eff (dilute limit)
        xb, sb = x_bc
        rel = np.hypot(sstar / cstar if np.isfinite(sstar) else 0.0, sb / xb if np.isfinite(sb) else 0.0)
        out.append(_derived("Delta_eff", float(delta) + np.log(cstar / xb), rel, ref="x_bc", n=n))
        nd = float(max(cstar, xb) > float(params["delta_eff_dilute_limit"]))
        out.append(_derived("Delta_eff_nondilute", nd, 0.0, ref="x_bc", n=n))
        info.update(Delta_eff=float(delta) + float(np.log(cstar / xb)), Delta_eff_nondilute=bool(nd))
    if not_applicable is not None:   # D4 section 26.3: no coexistence line, nothing to compare the far field with
        verdict, code, c, sig, lab = not_applicable, float("nan"), float("nan"), float("nan"), ""
    else:
        verdict, code, c, sig, lab = far_field_vs_coex(rows3, x_coex, x_coex_error, float(params["coex_factor"]))
    out.append(_derived("far_field_vs_coex_code", code, sig, region=lab, n=n))
    info.update(far_field_vs_coex=verdict, far_field_vs_coex_half=lab, far_field_vs_coex_c=c,
                far_field_vs_coex_sigma=sig, x_coex=x_coex, x_coex_error=x_coex_error)
    return out, info


# --------------------------------------------------------------------------------------------------- roles (19, 20)
def reference_roles(refs, accepted_x_bc: bool, params: dict) -> dict:
    """{ref label: "primary" | "reference_check" | "diagnostic" | "half_variant"} for D3 section 19."""
    roles = {}
    primary = None
    for lab in params.get("primary_order", ["x_bc", "x_iso", "given"]):
        if lab in refs and (lab != "x_bc" or accepted_x_bc):
            primary = lab
            break
    for lab in refs:
        if lab == primary:
            roles[lab] = "primary"
        elif lab in params.get("secondary", []):
            roles[lab] = "reference_check"
        else:
            roles[lab] = "diagnostic"
    roles["c_B_half"] = "half_variant"
    return roles
