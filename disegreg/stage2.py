"""Stage 2: everything per snapshot that follows cheaply from the Stage-1 cache (docs/DESIGN.md, Stages).

distances (3.1-3.4) -> glide-plane check (3.4) -> regions (4) -> counts, Gamma, partial separation (6) -> order, clusters (7).

The result is a flat list of records (quantity, region, basis, ref, value), the input of the tidy results table. Counts
are always written, so Gamma can be recomputed for any x_ref later. Gamma, E, alpha vs x_ref and c_B / x_ref are written
once per reference composition, named in ``ref`` (DEFINITIONS 5, rev. 4: until a run has its bulk control, against both
the in-cell far field c_B of the same snapshot and the isotherm x_iso).
"""

from __future__ import annotations

import time
from collections import Counter
from dataclasses import dataclass, field

import numpy as np

from . import alongline, cellstrain, composition, domains, frame, order, regions
from .cache import STRUCTURE_CODES, Snapshot
from .frame import SHOCKLEY
from .geometry import line_coverage, line_distances


@dataclass
class Stage2Result:
    records: list = field(default_factory=list)   # dicts: quantity, region, basis, ref, value
    info: dict = field(default_factory=dict)      # scalars and flags (mode, coverage, z_gp check, timings)
    # per-atom arrays, kept for plots and tests (not written to the tables)
    r: np.ndarray | None = None
    r_dxa: np.ndarray | None = None
    codes: np.ndarray | None = None
    cluster_size: np.ndarray | None = None

    def add(self, quantity, value, region="", basis="", ref=""):
        v = float(value) if value is not None else float("nan")
        self.records.append({"quantity": quantity, "region": region, "basis": basis, "ref": ref, "value": v})

    def value(self, quantity, region="", basis="", ref=None):
        """The record's value; ``ref`` may be left out if the quantity exists for one reference only."""
        hits = [rec for rec in self.records if rec["quantity"] == quantity and rec["region"] == region
                and rec["basis"] == basis and (ref is None or rec["ref"] == ref)]
        if len(hits) == 1:
            return hits[0]["value"]
        if not hits:
            raise KeyError((quantity, region, basis, ref))
        raise KeyError(f"{(quantity, region, basis)} exists for several references "
                       f"{sorted(h['ref'] for h in hits)}: give ref=")


def analyse_snapshot(snap: Snapshot, definitions, a_cell: float, z_gp=None, x_ref=None, frame_matrix=None,
                     workers: int = -1, keep_arrays: bool = False, c_B_ref: bool = False, proposals=None,
                     manifest_tensile: str | None = None) -> Stage2Result:
    """All Stage-2 quantities of one snapshot.

    a_cell : lattice parameter the cell was built with (manifest), for the neighbour-shell cut-offs.
    z_gp   : glide-plane height from the manifest; None -> taken from the lines (and flagged).
    x_ref  : reference solute fraction(s): a number (ref label "given"), or {label: value}, e.g. {"x_iso": 6.85e-3};
             None -> counts and local quantities only.
    c_B_ref: also use this snapshot's own far-field concentration c_B as a reference (ref label "c_B").
    frame_matrix : rows = crystal directions of X, Y, Z (Manifest.frame_matrix()); None -> no crystal-frame segment table.
    proposals : the parameters of the still open v0.2 proposals (definitions.load_proposals()); None -> quantities of the
             definition set only. With them, the proposal quantities are added (status proposal in the results table):
             ordered-domain sizes (P5). The along-line core spectrum (D2 section 16, was P4) comes from the definition set
             itself: computed with D2, not with D1.
    manifest_tensile : the manifest's optional ``tensile_half`` (D3 section 25), checked against the layer counts.
    With D3 (``cell_strain`` in the definition set) the cell-strain quantities of sections 18, 22, 24, 25 are added
    (cellstrain.py); every D1/D2 record stays the same.
    """
    t0 = time.perf_counter()
    res = Stage2Result()
    cell = snap.cell()
    pos = snap.positions.astype(float)
    inp = definitions["input"]
    solute = snap.types == int(inp["type_solute"])
    acna = snap.acna
    dist, reg, comp, ordp = (definitions[k] for k in ("distance", "regions", "composition", "order"))
    fb = dist["fallback_axis"]

    # ---- distances (3.1 - 3.4)
    excluded, z_lo, z_hi = regions.excluded_mask(pos, float(reg["surface_exclusion"]))
    nonfcc = ~excluded & (acna != STRUCTURE_CODES["fcc"])
    core = acna == STRUCTURE_CODES["other"]
    lines = snap.polylines()
    ld = line_distances(cell, pos, lines, nonfcc, core, a_cell, spacing=float(dist["polyline_spacing"]),
                        n_images=int(dist["periodic_images"]), slab_width=float(fb["slab_width"]),
                        smoothing_slabs=int(fb["smoothing_slabs"]), connectivity_cutoff_a=float(fb["connectivity_cutoff_a"]),
                        min_slab_fraction=float(fb["min_slab_fraction"]), dxa_assign_cutoff_a=float(fb["dxa_assign_cutoff_a"]),
                        active_below_dxa_coverage=float(fb["active_below_dxa_coverage"]), workers=workers)
    shockley = snap.polylines(families={SHOCKLEY})
    f_shockley = line_coverage(cell, shockley, float(dist["polyline_spacing"]))
    fam = Counter(snap.seg_family.tolist())
    res.info.update(mode=ld.mode, f_cov=ld.f_cov, f_shockley=f_shockley, n_axes=len(ld.axes), n_clusters=ld.n_clusters,
                    n_slabs=ld.n_slabs, f_cov_axis=[float(f) for f in ld.f_cov_axis],
                    n_active_slabs=[int(a.sum()) for a in ld.active], segments=dict(fam),
                    non_shockley_segments=int(sum(v for k, v in fam.items() if k != SHOCKLEY)),
                    length_per_family={f: float(snap.seg_length[snap.seg_family == f].sum()) for f in fam},
                    z_lo=z_lo, z_hi=z_hi)
    for q in ("f_cov", "f_shockley", "n_axes", "n_clusters"):
        res.add(q, res.info[q])
    res.add("n_active_slabs", sum(res.info["n_active_slabs"]))
    # 1 where the fallback axis is used somewhere (Gamma(40 A) must then be quoted as the check, DEFINITIONS 6)
    res.add("fallback_active", float(ld.mode in ("mixed", "axis")))
    for f, length in res.info["length_per_family"].items():
        res.add("dxa_length", length, region=f)
    if frame_matrix is not None:
        table = frame.segment_table(snap, frame_matrix, a_cell)
        F = np.asarray(frame_matrix, float)
        b_tot = frame.total_burgers(table, x_axis=F[0])
        res.info.update(segment_table=table, b_total_crystal_a=[round(float(x), 5) for x in b_tot],
                        b_total_label=frame.burgers_label(b_tot),
                        b_total_character_angle=frame.character_angle(b_tot, F[0]) if np.any(b_tot) else float("nan"))
        for r in table:
            res.add("segment_character_angle", r["character_angle"], region=f"{r['segment']}:{r['b_label'] or r['family']}")
        res.add("b_total_character_angle", res.info["b_total_character_angle"])

    # ---- glide plane (3.4) and regions (4)
    z_lines, src = regions.z_gp_from_lines(cell, shockley, [ax.polyline(cell) for ax in ld.axes],
                                           float(dist["polyline_spacing"]))
    gp = regions.glide_plane(z_gp, z_lines, src, a_cell, float(dist["z_gp_tolerance_planes"]))
    res.info.update(z_gp=gp.z_gp, z_gp_source=gp.source, z_gp_lines=gp.z_lines, z_gp_lines_source=gp.lines_source,
                    z_gp_difference=gp.difference, z_gp_flag=gp.flag)
    for q in ("z_gp", "z_gp_lines", "z_gp_difference"):
        res.add(q, res.info[q])
    res.add("z_gp_flag", gp.flag)
    if not np.isfinite(gp.z_gp):
        raise ValueError("no glide-plane height: no z_gp given and neither Shockley lines nor fallback axes found")
    codes = regions.assign_regions(pos, acna, ld.r, excluded, gp.z_gp, reg)
    slab40 = regions.far_slab40_mask(pos, acna, excluded, gp.z_gp, float(reg["far_slab40_half_width"]))

    # ---- composition (6)
    radii = (list(comp["gamma_curve_radii"]) + [comp["headline_radius"], comp["check_radius"]]
             + list(reg["radial_bins"][1:]))
    cnt = composition.count(solute, codes, ld.r, ld.r_dxa, reg["radial_bins"], radii, cell.line_length, slab40)
    L = cnt.L_x
    res.add("L_x", L)
    refs = {} if x_ref is None else ({"given": float(x_ref)} if np.isscalar(x_ref) else
                                     {str(k): float(v) for k, v in x_ref.items()})
    if c_B_ref:
        b = cnt.regions.index("B")
        refs["c_B"] = float(composition.concentration(cnt.nsol_region[b], cnt.n_region[b]))
    res.info["refs"] = dict(refs)
    for k, code in enumerate(cnt.regions):
        res.add("N", cnt.n_region[k], region=code)
        res.add("N_sol", cnt.nsol_region[k], region=code)
        res.add("c", composition.concentration(cnt.nsol_region[k], cnt.n_region[k]), region=code)
    res.add("N", cnt.n_far_slab40, region="far_slab40")
    res.add("N_sol", cnt.nsol_far_slab40, region="far_slab40")
    res.add("c", composition.concentration(cnt.nsol_far_slab40, cnt.n_far_slab40), region="far_slab40")
    for basis in ("r", "r_dxa"):
        for lab, n, ns in zip(cnt.bin_labels, cnt.n_bin[basis], cnt.nsol_bin[basis]):
            res.add("N_bin", n, region=lab, basis=basis)
            res.add("N_sol_bin", ns, region=lab, basis=basis)
            res.add("c_bin", composition.concentration(ns, n), region=lab, basis=basis)
        for R, n, ns in zip(cnt.radii, cnt.n_inside[basis], cnt.nsol_inside[basis]):
            res.add("N_inside", n, region=f"{R:g}", basis=basis)
            res.add("N_sol_inside", ns, region=f"{R:g}", basis=basis)
            for lab, xr in refs.items():
                res.add("Gamma", composition.excess(ns, n, xr, L), region=f"{R:g}", basis=basis, ref=lab)
    c_B = res.value("c", region="B")
    for lab, xr in refs.items():
        res.add("x_ref", xr, ref=lab)
        if lab != "c_B":
            res.add("c_B_over_x_ref", c_B / xr if xr > 0 else float("nan"), ref=lab)
        for k, code in enumerate(cnt.regions):
            if code == "X":
                continue
            res.add("Gamma_region", composition.excess(cnt.nsol_region[k], cnt.n_region[k], xr, L), region=code, ref=lab)
            with np.errstate(invalid="ignore", divide="ignore"):
                res.add("E", composition.concentration(cnt.nsol_region[k], cnt.n_region[k]) / xr, region=code, ref=lab)
    ps = composition.partial_separation(cell, shockley, float(comp["partial_separation_bin"]),
                                        float(dist["polyline_spacing"]), float(comp["partial_merge_distance"]))
    res.add("partial_separation_mean", ps.mean)
    res.add("partial_separation_std", ps.std)
    res.add("partial_separation_valid_bins", ps.n_valid)
    res.info.update(partial_separation_bins=ps.n_bins, n_shockley_polylines=ps.n_partials)

    # ---- along-line core composition and spectrum (D2 section 16; not in D1)
    if "alongline" in definitions.params:
        pa = definitions["alongline"]
        sel = np.isin(codes, [regions.code_index(c) for c in pa["regions"]])
        al = alongline.profile(cell, pos, solute, sel, float(pa["bin_width"]))
        alongline.records(al, res.add)
        res.info.update(alongline_q_peak=al.q_peak, alongline_p_peak=al.p_peak, alongline_dispersion=al.dispersion)

    # ---- order and clusters (7)
    sh = order.shell_pairs(cell, pos, a_cell, float(ordp["shell1_cutoff_a"]), float(ordp["shell2_cutoff_a"]))
    nc = order.neighbour_counts(len(pos), solute, sh)
    ob = order.order_by_region(solute, codes, nc)
    size = order.solute_cluster_sizes(len(pos), solute, sh)
    cb = order.clusters_by_region(size, solute, codes)
    for k, code in enumerate(ob.regions):
        if code == "X":
            continue
        for q in ("z1", "z2", "p1", "p2", "alpha1_local", "alpha2_local", "R2"):
            res.add(q, getattr(ob, q)[k], region=code)
        for lab, xr in refs.items():
            res.add("alpha1_xref", order.warren_cowley(ob.p1[k], xr), region=code, ref=lab)
            res.add("alpha2_xref", order.warren_cowley(ob.p2[k], xr), region=code, ref=lab)
        res.add("cluster_mean_size", cb.mean_size[k], region=code)
        res.add("cluster_frac_isolated", cb.frac_isolated[k], region=code)
        res.add("cluster_max_size", cb.max_size[k], region=code)
    # ---- D3 sections 18, 22, 24, 25: cell strain of the single-dislocation cell (not in D1, D2)
    if "cell_strain" in definitions.params:
        cs, om = definitions["cell_strain"], definitions["order_monitor"]
        z = pos[:, 2]
        halves = cellstrain.half_records(z, gp.z_gp, codes, solute, cs, res.add)
        interior = codes != regions.code_index("X")
        cellstrain.gamma_half_records(z, gp.z_gp, solute, {"r": ld.r, "r_dxa": ld.r_dxa}, interior, radii,
                                      halves["B-"], halves["B+"], L, float(cs["local_half_min_radius"]), res.add)
        mcodes = cellstrain.monitor_codes(z, gp.z_gp, codes, excluded, float(cs["band_half_width"]), om["band"])
        nuc = cellstrain.l12_nuclei(solute, nc, sh, int(om["max_solute_1st"]), int(om["min_solute_2nd"]),
                                    int(om["min_nucleus_solute"]))
        cellstrain.monitor_records(mcodes, solute, nc, size, nuc, res.add)
        lc = cellstrain.layer_counts(z, gp.z_gp, interior, a_cell, float(cs["layer_min_distance"]),
                                     float(cs["layer_gap_fraction"]), float(cs["layer_min_difference"]))
        b_y = None
        if frame_matrix is not None and np.all(np.isfinite(res.info.get("b_total_crystal_a", [np.nan]))):
            b_y = float(np.asarray(frame_matrix, float)[1] @ np.asarray(res.info["b_total_crystal_a"], float)) * a_cell
        res.info.update(cellstrain.tensile_records(lc, res.add, b_y, float(cell.H[1, 1]), manifest_tensile))
        res.info.update(c_B_lower=halves["B-"], c_B_upper=halves["B+"], c_Bstar=halves["c_Bstar"])
    # ---- [PROPOSAL v0.2] P5: ordered-domain sizes
    if proposals is not None and "ordered_domains" in proposals.params:
        po = proposals["ordered_domains"]
        dom = domains.find_domains(solute, nc, sh, codes, a_cell, int(po["max_solute_1st"]), int(po["min_solute_2nd"]),
                                   int(po["min_domain_solute"]), float(po["volume_per_solute_a3"]),
                                   bool(po.get("include_border", False)))
        domains.records(dom, solute, codes, res.add)
    res.info["timing_s"] = round(time.perf_counter() - t0, 3)
    if keep_arrays:
        res.r, res.r_dxa, res.codes, res.cluster_size = ld.r, ld.r_dxa, codes, size
    return res


BULK_REGION = "interior"


def analyse_bulk_snapshot(snap: Snapshot, definitions, a_cell: float, keep_arrays: bool = False,
                          proposals=None) -> Stage2Result:
    """Stage 2 of a bulk-control snapshot (no dislocation, DEFINITIONS 5): composition, order and clusters of the interior.

    Interior = every atom, all structure labels, except region X when the cell is NOT periodic in Z (same z faces as the
    dislocation cells: fixed layers or free surfaces); a cell periodic in Z has no excluded layer. The records use
    region "interior": N, N_sol, c (= x_bc of this snapshot), and the order / cluster quantities of section 7 with c_ref
    = the interior's own c. Nothing here depends on a line, so there are no distances, Gamma or E.
    """
    t0 = time.perf_counter()
    res = Stage2Result()
    cell = snap.cell()
    pos = snap.positions.astype(float)
    inp, reg, ordp = (definitions[k] for k in ("input", "regions", "order"))
    solute = snap.types == int(inp["type_solute"])
    if bool(snap.pbc[2]):
        excluded = np.zeros(len(pos), dtype=bool)
        z_lo = z_hi = float("nan")
    else:
        excluded, z_lo, z_hi = regions.excluded_mask(pos, float(reg["surface_exclusion"]))
    codes = np.where(excluded, regions.code_index("X"), regions.code_index("B")).astype(np.int8)
    n_int, ns_int = int((~excluded).sum()), int((solute & ~excluded).sum())
    res.info.update(cell_type="bulk_control", z_excluded=not bool(snap.pbc[2]), z_lo=z_lo, z_hi=z_hi,
                    n_interior=n_int, n_solute_interior=ns_int)
    res.add("N", n_int, region=BULK_REGION)
    res.add("N_sol", ns_int, region=BULK_REGION)
    res.add("c", composition.concentration(ns_int, n_int), region=BULK_REGION)
    res.add("N", int(excluded.sum()), region="X")
    res.add("N_sol", int((solute & excluded).sum()), region="X")
    sh = order.shell_pairs(cell, pos, a_cell, float(ordp["shell1_cutoff_a"]), float(ordp["shell2_cutoff_a"]))
    nc = order.neighbour_counts(len(pos), solute, sh)
    ob = order.order_by_region(solute, codes, nc)
    size = order.solute_cluster_sizes(len(pos), solute, sh)
    cb = order.clusters_by_region(size, solute, codes)
    k = regions.code_index("B")
    for q in ("z1", "z2", "p1", "p2", "alpha1_local", "alpha2_local", "R2"):
        res.add(q, getattr(ob, q)[k], region=BULK_REGION)
    res.add("cluster_mean_size", cb.mean_size[k], region=BULK_REGION)
    res.add("cluster_frac_isolated", cb.frac_isolated[k], region=BULK_REGION)
    res.add("cluster_max_size", cb.max_size[k], region=BULK_REGION)
    if proposals is not None and "ordered_domains" in proposals.params:   # [PROPOSAL v0.2] P5, as in the dislocation cell
        po = proposals["ordered_domains"]
        dom = domains.find_domains(solute, nc, sh, codes, a_cell, int(po["max_solute_1st"]), int(po["min_solute_2nd"]),
                                   int(po["min_domain_solute"]), float(po["volume_per_solute_a3"]),
                                   bool(po.get("include_border", False)))
        sel = dom.big & (dom.region == k)
        res.add("domain_frac_ordered", (dom.ordered & ~excluded).sum() / ns_int if ns_int else float("nan"),
                region=BULK_REGION)
        res.add("domain_n", int(sel.sum()), region=BULK_REGION)
        res.add("domain_d_mean", float(dom.diameter[sel].mean()) if sel.any() else float("nan"), region=BULK_REGION)
        res.add("domain_d_max", float(dom.diameter[sel].max()) if sel.any() else float("nan"), region=BULK_REGION)
    res.info["timing_s"] = round(time.perf_counter() - t0, 3)
    if keep_arrays:
        res.codes, res.cluster_size = codes, size
    return res
