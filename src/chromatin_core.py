"""Shared chromatin overlay & statistical contrast core for chromatin-repair (DEV / SANDBOX).

Imports read-only primitives from frozen weft-phase (AUDIT 3 accepted eb6ae29) and enforces
ChromatinRepairSplitGuard as the VERY FIRST statement in every genomic loop.

Implements:
  1. DEV-only hg38 FASTA, whole-147bp umap+non-rmsk+non-TRF masks, GSE296340 -1 bp dyads,
     and hg19->hg38 FastChainLiftOverSplit.
  2. Universal 100%-human-map-free Mouse GSE82127 chemical DEV Kirchhoff rank-12 templates
     at M = 6, 10, 12, 15 bp (+ zero-parameter WW-SS baseline).
  3. A1 masked rank-12 map-free rotational tests + donor-cluster paired swap contrasts.
  4. A2 physical GSE296340 -1 bp dyad overlays:
     - Rotational [-73..+73] under BOTH 4-mer and 7-mer expectation conditioning (+ shift nulls)
     - Translational [-150..+150] (core_inner |d|<=50, core_full |d|<=73, SHL+-3.5 34<=|d|<=39,
       linker 80<=|d|<=120) under exact nearest-dyad 4-mer background conditioning
     - Within-cohort donor-cluster paired swap tests & 1,000 donor bootstraps
  5. Analytic MDE_80% & Kish N_donors_eff power diagnostics + Oracle-Fail checks.
"""

from __future__ import annotations

import sys
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

import numpy as np

WEFT_PHASE_PILOT = Path("/home/oliver/code/weft-phase/pilot")
WEFT_PHASE_DATA = Path("/home/oliver/code/weft-phase/data")
WEFT_SHARED = Path("/home/oliver/data/weft_shared")

if str(WEFT_PHASE_PILOT) not in sys.path:
    sys.path.insert(0, str(WEFT_PHASE_PILOT))

from audit3_vault_core import (  # noqa: E402
    ExactOEShiftNullCacheSplit,
    FastChainLiftOverSplit,
    build_split_masks,
    get_target_chroms,
    load_hg_split,
    load_split_dyads,
    precompute_dyad_4mer_split,
)
from dsp_core import (  # noqa: E402
    ALL_FREQS,
    DEV_SETS,
    F0,
    N_ON,
    _BASE_LUT as BASE_ENC,
    _basis,
    detrend_quad,
    encode_seqs,
    is_vault_final,
    narrowband_metrics,
    s1_coeffs,
)
from sandbox_phase_mc import (  # noqa: E402
    DPSS0_COS_NORM_147,
    F0_IDX,
    T_BASE_147,
    T_STEP_146,
    build_masked_gls_matrix,
    circular_phase_ci_deg,
    dinuc16_gls_batch,
    fit_rank12_template,
    is_held_out,
    wrap_deg,
)
from sandbox_v03_retroviral_causal import _compute_shl35_metric, greedy_thin_positions  # noqa: E402
from cp0_g03_dyads_and_acf import load_fasta_with_lens  # noqa: E402
from cp1_g10_positive_control import load_staged_tsv  # noqa: E402

from src.split_guard import ChromatinRepairSplitGuard  # noqa: E402

HG38_FA = WEFT_SHARED / "hg38.fa.gz"
HG38_UMAP = WEFT_PHASE_DATA / "ref" / "hg38_k50.umap.bed.gz"
HG38_RMSK = WEFT_SHARED / "annotations" / "hg38_rmsk.txt.gz"
HG38_TRF = WEFT_PHASE_DATA / "ref" / "hg38_simpleRepeat.txt.gz"
CHAIN_HG19_TO_HG38 = WEFT_PHASE_DATA / "ref" / "hg19ToHg38.over.chain.gz"
GSE296340_DEV_DYADS = WEFT_PHASE_DATA / "staged" / "human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz"

MM9_DEV_FA = WEFT_PHASE_DATA / "ref" / "mm9_dev.fa.gz"
MM9_CHEM_DYADS = WEFT_PHASE_DATA / "staged" / "mouse_gse82127_chem_dev_matched_dyads.tsv.gz"
MM9_CHEM_CTRLS = WEFT_PHASE_DATA / "staged" / "mouse_gse82127_chem_dev_matched_ctrls.tsv.gz"

T_TRANS_301 = np.arange(-150, 151, dtype=np.int64)
ZONE_CORE_INNER = (T_TRANS_301 >= -50) & (T_TRANS_301 <= 50)
ZONE_CORE_FULL = (T_TRANS_301 >= -73) & (T_TRANS_301 <= 73)
ZONE_SHL35 = (np.abs(T_TRANS_301) >= 34) & (np.abs(T_TRANS_301) <= 39)
ZONE_LINKER = (np.abs(T_TRANS_301) >= 80) & (np.abs(T_TRANS_301) <= 120)


@dataclass
class DevChromatinContext:
    """In-memory DEV-only chromatin context (hg38, masks, dyads, expectations, mouse templates)."""

    guard: ChromatinRepairSplitGuard
    hg38_seqs: dict[str, str]
    hg38_lens: dict[str, int]
    base_mask: dict[str, np.ndarray]
    win_ok: dict[str, np.ndarray]
    dyads_by_c: dict[str, np.ndarray]
    dyad_stats: dict[str, int]
    fast_lo: FastChainLiftOverSplit
    m4_rot: np.ndarray  # (256, 147)
    m7_rot: np.ndarray  # (16384, 147)
    m4_trans: np.ndarray  # (256, 301)
    shift_cache: ExactOEShiftNullCacheSplit
    mouse_templates: dict[int, dict]
    gls_matrices: dict[int, np.ndarray]
    dyad_ww_phi_deg: float
    dyad_ww_profile: np.ndarray


def precompute_dyad_7mer_dev(
    hg38_split: dict[str, str],
    dyads_by_c: dict[str, np.ndarray],
    guard: ChromatinRepairSplitGuard,
) -> np.ndarray:
    """Compute exact (16384, 147) 7-mer count matrix across masked DEV dyads.

    At offset d in [-73..+73] (column j = d + 73), counts centered 7-mer [dy+d-3 .. dy+d+3].
    """
    m7 = np.zeros((16384, 147), dtype=np.int32)
    bs = 40000
    for c in sorted(dyads_by_c.keys()):
        if not guard.allow_chrom(c):  # VERY FIRST GUARD
            continue
        dy = dyads_by_c[c]
        if dy.size == 0:
            continue
        s = hg38_split[c]
        L_c = len(s)
        dy = dy[(dy >= 76) & (dy < L_c - 77)]
        for st in range(0, dy.size, bs):
            p_b = dy[st : min(st + bs, dy.size)]
            codes = encode_seqs([s[int(p) - 76 : int(p) + 77] for p in p_b])  # len 153
            idx = np.zeros((codes.shape[0], 147), dtype=np.int32)
            ok = np.ones((codes.shape[0], 147), dtype=np.bool_)
            for k in range(7):
                bk = codes[:, k : k + 147]
                ok &= bk < 4
                idx = (idx << 2) | np.minimum(bk, 3).astype(np.int32)
            k7 = np.where(ok, idx, -1)
            for j in range(147):
                col = k7[:, j]
                col = col[col >= 0]
                if col.size:
                    m7[:, j] += np.bincount(col, minlength=16384).astype(np.int32)
    return m7


def precompute_trans_4mer_dev(
    hg38_split: dict[str, str],
    win_ok: dict[str, np.ndarray],
    dyads_by_c: dict[str, np.ndarray],
    guard: ChromatinRepairSplitGuard,
    stride: int = 10,
) -> np.ndarray:
    """Compute exact nearest-dyad 4-mer expectation matrix M4_trans (256, 301) for d in [-150..+150].

    Samples every `stride`-th whole-147bp-valid genomic base on DEV chroms so overlapping dyad flanks
    cannot be double-counted and background matches event masking identically.
    """
    m4_trans = np.zeros((256, 301), dtype=np.int64)
    chunk_sz = 2_000_000
    for c in sorted(guard.allowed_chroms):
        if not guard.allow_chrom(c):  # VERY FIRST GUARD
            continue
        dy = dyads_by_c.get(c, np.empty(0, dtype=np.int64))
        wm = win_ok[c]
        if dy.size == 0 or wm.size < 300:
            continue
        valid_pos = np.flatnonzero(wm)[::stride]
        s_bytes = np.frombuffer(hg38_split[c].encode("ascii"), dtype=np.uint8)
        L_c = s_bytes.size
        valid_pos = valid_pos[(valid_pos >= 155) & (valid_pos < L_c - 155)]
        for st in range(0, valid_pos.size, chunk_sz):
            pts = valid_pos[st : st + chunk_sz]
            d_near, _ = nearest_dyad_signed_offset(pts, dy, max_abs=150)
            in_z = np.abs(d_near) <= 150
            if not np.any(in_z):
                continue
            pz = pts[in_z]
            dz = d_near[in_z] + 150
            b0 = BASE_ENC[s_bytes[pz - 1]]
            b1 = BASE_ENC[s_bytes[pz]]
            b2 = BASE_ENC[s_bytes[pz + 1]]
            b3 = BASE_ENC[s_bytes[pz + 2]]
            ok4 = (b0 < 4) & (b1 < 4) & (b2 < 4) & (b3 < 4)
            if np.any(ok4):
                k4 = (
                    b0[ok4].astype(np.int64) * 64
                    + b1[ok4].astype(np.int64) * 16
                    + b2[ok4].astype(np.int64) * 4
                    + b3[ok4].astype(np.int64)
                )
                np.add.at(m4_trans, (k4, dz[ok4]), 1)
    return m4_trans


def nearest_dyad_signed_offset(
    pts: np.ndarray,
    dy: np.ndarray,
    max_abs: int = 150,
) -> tuple[np.ndarray, np.ndarray]:
    """For sorted dyads `dy` and sorted/unsorted positions `pts`, return (signed_d, nearest_dy_idx).

    Positions beyond `max_abs` get signed_d = 999999 and idx = -1.
    """
    n = pts.size
    if n == 0 or dy.size == 0:
        return np.full(n, 999999, dtype=np.int64), np.full(n, -1, dtype=np.int64)
    ix = np.searchsorted(dy, pts)
    ix_l = np.clip(ix - 1, 0, dy.size - 1)
    ix_r = np.clip(ix, 0, dy.size - 1)
    dl = np.where(ix > 0, pts - dy[ix_l], 10**9)
    dr = np.where(ix < dy.size, dy[ix_r] - pts, 10**9)
    choose_l = dl <= dr
    best_idx = np.where(choose_l, ix_l, ix_r)
    signed_d = pts - dy[best_idx]
    out_of_win = np.abs(signed_d) > max_abs
    signed_d = np.where(out_of_win, 999999, signed_d)
    best_idx = np.where(out_of_win, -1, best_idx)
    return signed_d, best_idx


def fit_mouse_templates_multi_m(
    mask_radii: Sequence[int] = (6, 10, 12, 15),
) -> tuple[dict[int, dict], dict[int, np.ndarray]]:
    """Fit universal 100%-human-map-free Mouse GSE82127 chemical DEV Kirchhoff rank-12 templates."""
    mm_seqs, _ = load_fasta_with_lens(MM9_DEV_FA, "mouse", set(DEV_SETS["mouse"]))
    mm_d = load_staged_tsv(MM9_CHEM_DYADS, "mouse")
    mm_c = load_staged_tsv(MM9_CHEM_CTRLS, "mouse")

    ps_f0 = {M: build_masked_gls_matrix(T_STEP_146, np.array([F0]), mask_radius=float(M), taper="dpss") for M in mask_radii}
    ps_all = {M: build_masked_gls_matrix(T_STEP_146, ALL_FREQS, mask_radius=float(M), taper="dpss") for M in mask_radii}
    sum_d = {M: np.zeros(16, dtype=np.complex128) for M in mask_radii}
    sum_c = {M: np.zeros(16, dtype=np.complex128) for M in mask_radii}
    cov_c = {M: np.zeros((16, 16), dtype=np.complex128) for M in mask_radii}
    nd = nc = 0
    bs = 40000
    for c in sorted(DEV_SETS["mouse"]):
        if is_held_out("mouse", c):  # VERY FIRST GUARD
            continue
        s = mm_seqs[c]
        for is_d, arr in ((True, mm_d[c]), (False, mm_c[c])):
            for st in range(0, arr.size, bs):
                p_sub = arr[st : min(st + bs, arr.size)]
                codes = encode_seqs([s[int(p) - 73 : int(p) + 74] for p in p_sub])
                if is_d:
                    nd += p_sub.size
                else:
                    nc += p_sub.size
                for M in mask_radii:
                    z = dinuc16_gls_batch(codes, ps_f0[M])[:, :, 0]
                    if is_d:
                        sum_d[M] += z.sum(axis=0)
                    else:
                        sum_c[M] += z.sum(axis=0)
                        cov_c[M] += z.T @ z.conj()

    templates: dict[int, dict] = {}
    for M in mask_radii:
        mu_c = sum_c[M] / max(nc, 1)
        cov_mat = cov_c[M] / max(nc, 1) - np.outer(mu_c, mu_c.conj())
        templates[M] = fit_rank12_template(sum_d[M] / max(nd, 1), mu_c, cov_mat, rank=12)
    return templates, ps_all


def load_dev_chromatin_context(
    guard: ChromatinRepairSplitGuard,
    mask_radii: Sequence[int] = (6, 10, 12, 15),
    dyad_ww_sample_cap: int = 200_000,
) -> DevChromatinContext:
    """Load all DEV-only chromatin references, masks, dyads, expectations, and mouse templates."""
    guard.allowed_splits  # ensures guard is active
    if guard.allowed_splits != frozenset({"DEV"}):
        raise PermissionError(f"load_dev_chromatin_context is strictly DEV-only; got {guard.allowed_splits}")

    print("[chromatin_core] Loading hg38 DEV autosomes and whole-147bp masks...", flush=True)
    hg38_seqs, hg38_lens = load_hg_split(HG38_FA, "DEV")
    base_mask, win_ok = build_split_masks(hg38_seqs, hg38_lens, "DEV", HG38_UMAP, HG38_RMSK, HG38_TRF)
    dyads_by_c, dyad_stats = load_split_dyads(GSE296340_DEV_DYADS, win_ok, "DEV")
    fast_lo = FastChainLiftOverSplit(CHAIN_HG19_TO_HG38, "DEV")

    print(
        f"[chromatin_core] Loaded {len(hg38_seqs)} DEV chroms, "
        f"{dyad_stats['n_dyads_after_whole147_mask']:,} whole-147bp-valid GSE296340 (-1 bp) dyads.",
        flush=True,
    )

    print("[chromatin_core] Computing 4-mer, 7-mer, and translational [-150..+150] dyad expectations...", flush=True)
    m4_rot, _ = precompute_dyad_4mer_split(hg38_seqs, dyads_by_c, "DEV")
    m7_rot = precompute_dyad_7mer_dev(hg38_seqs, dyads_by_c, guard)
    m4_trans = precompute_trans_4mer_dev(hg38_seqs, win_ok, dyads_by_c, guard, stride=10)
    shift_cache = ExactOEShiftNullCacheSplit(hg38_seqs, dyads_by_c, "DEV", k_mer=4, is_half=False, k_shifts=16, seed=2201)

    # Reference GSE296340 WW-SS profile for Stipulation-S1 plots
    from dsp_core import channel_signals

    ww_sum = np.zeros(146, dtype=np.float64)
    n_ww = 0
    for c in sorted(guard.allowed_chroms):
        if not guard.allow_chrom(c):  # VERY FIRST GUARD
            continue
        dy = dyads_by_c[c]
        if dy.size == 0:
            continue
        take = dy[:: max(1, dy.size // (dyad_ww_sample_cap // max(len(guard.allowed_chroms), 1)))]
        s = hg38_seqs[c]
        codes147 = encode_seqs([s[int(p) - 73 : int(p) + 74] for p in take])
        ww, _ = channel_signals(codes147)["WW-SS"]
        ww_sum += ww.sum(axis=0)
        n_ww += take.size
    dyad_ww_prof = ww_sum / max(n_ww, 1)
    z_ww = s1_coeffs(dyad_ww_prof[None, :], T_STEP_146, ALL_FREQS, detrend=True)[0]
    dyad_ww_phi = wrap_deg(float(-np.degrees(np.angle(z_ww[F0_IDX]))))

    print("[chromatin_core] Fitting 100%-human-map-free Mouse GSE82127 DEV rank-12 templates...", flush=True)
    mouse_templates, gls_matrices = fit_mouse_templates_multi_m(mask_radii)

    return DevChromatinContext(
        guard=guard,
        hg38_seqs=hg38_seqs,
        hg38_lens=hg38_lens,
        base_mask=base_mask,
        win_ok=win_ok,
        dyads_by_c=dyads_by_c,
        dyad_stats=dyad_stats,
        fast_lo=fast_lo,
        m4_rot=m4_rot,
        m7_rot=m7_rot,
        m4_trans=m4_trans,
        shift_cache=shift_cache,
        mouse_templates=mouse_templates,
        gls_matrices=gls_matrices,
        dyad_ww_phi_deg=dyad_ww_phi,
        dyad_ww_profile=dyad_ww_prof,
    )


def thin_events_per_donor(
    chroms: Sequence[str],
    pos0: np.ndarray,
    donors: Sequence[str],
    min_dist: int = 200,
    seed: int = 42,
) -> np.ndarray:
    """Return boolean mask keeping at most one event per `min_dist` bp within each (donor, chrom)."""
    n = pos0.size
    keep_idx: list[int] = []
    by_dc: dict[tuple[str, str], list[tuple[int, int]]] = defaultdict(list)
    for i in range(n):
        by_dc[(donors[i], chroms[i])].append((int(pos0[i]), i))
    for (_, _), items in by_dc.items():
        if len(items) == 1:
            keep_idx.append(items[0][1])
            continue
        pos_arr = np.array([it[0] for it in items], dtype=np.int64)
        # If multiple events share exact pos0, pick deterministically then thin
        uniq_p, first_i = np.unique(pos_arr, return_index=True)
        kept_p = set(int(x) for x in greedy_thin_positions(uniq_p, min_dist=min_dist, seed=seed))
        for p, orig_i in items:
            if p in kept_p:
                keep_idx.append(orig_i)
                kept_p.remove(p)
    mask = np.zeros(n, dtype=np.bool_)
    if keep_idx:
        mask[np.array(keep_idx, dtype=np.int64)] = True
    return mask


def summarize_power_and_donors(donors: Sequence[str]) -> dict:
    """Compute N_events, N_donors, Kish N_donors_eff, top3 share, and analytical MDE_80%."""
    cnt: dict[str, int] = defaultdict(int)
    for d in donors:
        cnt[d] += 1
    arr = np.array(list(cnt.values()), dtype=np.float64)
    n_tot = int(arr.sum())
    if arr.size == 0 or n_tot == 0:
        return {
            "n_events": 0,
            "n_donors": 0,
            "kish_N_donors_eff": 0.0,
            "top3_donor_share": 0.0,
            "mde80_on_dyad_40pct": 9.999,
            "mde80_on_dyad_donor_clustered": 9.999,
        }
    kish = float((arr.sum() ** 2) / (arr ** 2).sum())
    top3 = float(np.sort(arr)[::-1][:3].sum() / n_tot)
    deff = float(arr.size / max(kish, 1.0))
    mde_on_dyad = float(2.80 * np.sqrt(2.0 / max(0.40 * n_tot, 1.0)))
    mde_clustered = float(2.80 * np.sqrt(2.0 * deff / max(0.40 * n_tot, 1.0)))
    return {
        "n_events": n_tot,
        "n_donors": int(arr.size),
        "kish_N_donors_eff": round(kish, 2),
        "top3_donor_share": round(top3, 4),
        "mde80_on_dyad_40pct": round(mde_on_dyad, 5),
        "mde80_on_dyad_donor_clustered": round(mde_clustered, 5),
    }


def _collect_a1_donor_sums(
    ctx: DevChromatinContext,
    pos_by_c: dict[str, np.ndarray],
    donors_by_c: dict[str, list[str]],
    mask_radius: int,
    max_events: int = 120_000,
    seed: int = 5101,
) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray], dict[str, float]]:
    """Compute per-donor paired (event - local 3-mer+mask matched control) complex Z_12 and Z_ww sums."""
    rng = np.random.default_rng([2026, 12, 6, seed])
    P = ctx.gls_matrices[mask_radius]
    tmpl = ctx.mouse_templates[mask_radius]
    w12_conj = tmpl["w12"].conj()
    w_ww_conj = tmpl["w_ww"].conj()
    F = ALL_FREQS.size

    all_c, all_p, all_d = [], [], []
    for c in sorted(ctx.guard.allowed_chroms):
        if not ctx.guard.allow_chrom(c):  # VERY FIRST GUARD
            continue
        ps = pos_by_c.get(c, np.empty(0, dtype=np.int64))
        ds = donors_by_c.get(c, [])
        if ps.size == 0:
            continue
        all_c.append(np.full(ps.size, c, dtype=object))
        all_p.append(ps)
        all_d.append(np.array(ds, dtype=object))
    if not all_p:
        return {}, {}, {}

    c_arr = np.concatenate(all_c)
    p_arr = np.concatenate(all_p)
    d_arr = np.concatenate(all_d)
    if p_arr.size > max_events:
        sel = rng.choice(p_arr.size, size=max_events, replace=False)
        sel.sort()
        c_arr, p_arr, d_arr = c_arr[sel], p_arr[sel], d_arr[sel]

    d_z12: dict[str, np.ndarray] = {}
    d_zww: dict[str, np.ndarray] = {}
    d_n: dict[str, float] = defaultdict(float)

    offsets = np.concatenate([np.arange(-500, -199), np.arange(200, 501)])
    bs = 15000
    for c in sorted(ctx.guard.allowed_chroms):
        if not ctx.guard.allow_chrom(c):  # VERY FIRST GUARD
            continue
        mc = c_arr == c
        if not np.any(mc):
            continue
        ps = p_arr[mc]
        ds = d_arr[mc]
        s = ctx.hg38_seqs[c]
        L_c = len(s)
        s_bytes = np.frombuffer(s.encode("ascii"), dtype=np.uint8)
        wm = ctx.win_ok[c]

        # 3-mer & whole-147bp-mask matched local control within +/-500 bp (>=200 bp)
        ctrl_p = np.full(ps.size, -1, dtype=np.int64)
        for i_k in range(ps.size):
            p0 = int(ps[i_k])
            if p0 < 76 or p0 >= L_c - 76:
                continue
            b0_0, b1_0, b2_0 = BASE_ENC[s_bytes[p0 - 1]], BASE_ENC[s_bytes[p0]], BASE_ENC[s_bytes[p0 + 1]]
            if b0_0 >= 4 or b1_0 >= 4 or b2_0 >= 4:
                continue
            t0 = int(b0_0) * 16 + int(b1_0) * 4 + int(b2_0)
            cand = p0 + offsets
            cand = cand[(cand >= 76) & (cand < L_c - 76)]
            cand = cand[wm[cand]]
            if cand.size == 0:
                continue
            cb0 = BASE_ENC[s_bytes[cand - 1]]
            cb1 = BASE_ENC[s_bytes[cand]]
            cb2 = BASE_ENC[s_bytes[cand + 1]]
            hit = np.flatnonzero((cb0 * 16 + cb1 * 4 + cb2) == t0)
            if hit.size > 0:
                ctrl_p[i_k] = int(cand[hit[rng.integers(hit.size)]])

        ok = ctrl_p >= 76
        ps, ctrl_p, ds = ps[ok], ctrl_p[ok], ds[ok]
        if ps.size == 0:
            continue

        for st in range(0, ps.size, bs):
            en = min(st + bs, ps.size)
            pb = ps[st:en]
            cpb = ctrl_p[st:en]
            db = ds[st:en]
            c_ev = encode_seqs([s[int(p) - 73 : int(p) + 74] for p in pb])
            c_ct = encode_seqs([s[int(p) - 73 : int(p) + 74] for p in cpb])
            z16_diff = dinuc16_gls_batch(c_ev, P) - dinuc16_gls_batch(c_ct, P)
            z12_b = np.tensordot(z16_diff, w12_conj, axes=([1], [0]))
            zww_b = np.tensordot(z16_diff, w_ww_conj, axes=([1], [0]))
            for i_row, don in enumerate(db):
                if don not in d_z12:
                    d_z12[don] = np.zeros(F, dtype=np.complex128)
                    d_zww[don] = np.zeros(F, dtype=np.complex128)
                d_z12[don] += z12_b[i_row]
                d_zww[don] += zww_b[i_row]
                d_n[don] += 1.0

    return d_z12, d_zww, dict(d_n)


def _summarize_a1_from_donor_sums(
    d_z: dict[str, np.ndarray],
    d_n: dict[str, float],
    n_perm: int = 1000,
    seed: int = 5201,
) -> dict:
    donors = sorted(d_n.keys())
    D = len(donors)
    n_pairs = float(sum(d_n.values()))
    if D < 5 or n_pairs < 30:
        return {"n_paired_a1": int(n_pairs), "n_donors_a1": D}
    rng = np.random.default_rng([2026, 12, 6, seed])
    Z = np.vstack([d_z[d] for d in donors])  # (D, F)
    w = np.array([d_n[d] for d in donors], dtype=np.float64)
    kish = float((w.sum() ** 2) / (w ** 2).sum())
    z_bar = Z.sum(axis=0) / max(n_pairs, 1.0)
    s1 = np.abs(z_bar) ** 2
    r_nb, d_nb = narrowband_metrics(s1[:N_ON], s1[N_ON:])
    p_star = float(1.0 / ALL_FREQS[int(np.argmax(s1[:N_ON]))])
    phi_pred = wrap_deg(float(np.degrees(np.angle(z_bar[F0_IDX]))))

    signs = rng.choice(np.array([-1.0, 1.0]), size=(n_perm, D))
    p_s1 = np.abs((signs @ Z) / max(n_pairs, 1.0)) ** 2
    p_fwer = float((1 + np.sum(np.max(p_s1[:, :N_ON], axis=1) >= float(np.max(s1[:N_ON])))) / (n_perm + 1))
    p_f0 = float((1 + np.sum(p_s1[:, F0_IDX] >= float(s1[F0_IDX]))) / (n_perm + 1))

    n_boot = 1000
    b_idx = rng.integers(0, D, size=(n_boot, D))
    phi_boot = np.empty(n_boot, dtype=np.float64)
    amp_boot = np.empty(n_boot, dtype=np.float64)
    zf0 = Z[:, F0_IDX]
    for bi in range(n_boot):
        ix = b_idx[bi]
        zb = zf0[ix].sum() / max(w[ix].sum(), 1.0)
        phi_boot[bi] = wrap_deg(float(np.degrees(np.angle(zb))))
        amp_boot[bi] = float(abs(zb))
    ci_95, ci_se = circular_phase_ci_deg(phi_pred, phi_boot)
    var_don = float(np.sum(np.abs(zf0) ** 2)) / max(n_pairs ** 2, 1.0)
    snr_z = float(abs(z_bar[F0_IDX]) / np.sqrt(max(var_don, 1e-18)))

    return {
        "n_paired_a1": int(n_pairs),
        "n_donors_a1": D,
        "kish_N_donors_eff": round(kish, 2),
        "P_star_bp": round(p_star, 3),
        "R_nb": round(r_nb, 3),
        "Delta_nb": round(d_nb, 6),
        "p_FWER_donor_flip_1000": round(p_fwer, 5),
        "p_f0_donor_flip_1000": round(p_f0, 5),
        "snr_z_f0": round(snr_z, 3),
        "phi_pred_A1_MC_deg": round(phi_pred, 2),
        "phi_pred_ci95_deg": ci_95,
        "phi_pred_se_deg": ci_se,
        "amp_norm_f0": round(float(abs(z_bar[F0_IDX])), 5),
        "amp_boot95_ci": [round(float(np.percentile(amp_boot, 2.5)), 5), round(float(np.percentile(amp_boot, 97.5)), 5)],
        "s1_spectrum_63": [round(float(x), 7) for x in s1],
    }


def compare_a1_donor_swap(
    d_z_x: dict[str, np.ndarray],
    d_n_x: dict[str, float],
    d_z_y: dict[str, np.ndarray],
    d_n_y: dict[str, float],
    n_perm: int = 1000,
    seed: int = 5301,
    paired_only: bool = True,
) -> dict:
    """Within-cohort donor-cluster swap contrast in A1 between Arm X and Arm Y."""
    if paired_only:
        donors = sorted(set(d_n_x.keys()) & set(d_n_y.keys()))
    else:
        donors = sorted(set(d_n_x.keys()) | set(d_n_y.keys()))
    D = len(donors)
    if D < 5:
        return {"n_donors_contrast": D, "paired_only": paired_only}
    rng = np.random.default_rng([2026, 12, 6, seed])
    F = ALL_FREQS.size
    z0 = np.zeros(F, dtype=np.complex128)
    Zx = np.vstack([d_z_x.get(d, z0) for d in donors])
    Zy = np.vstack([d_z_y.get(d, z0) for d in donors])
    nx = np.array([d_n_x.get(d, 0.0) for d in donors], dtype=np.float64)
    ny = np.array([d_n_y.get(d, 0.0) for d in donors], dtype=np.float64)
    nx_tot = max(float(nx.sum()), 1.0)
    ny_tot = max(float(ny.sum()), 1.0)
    if nx_tot < 30 or ny_tot < 30:
        return {"n_donors_contrast": D, "n_x": int(nx_tot), "n_y": int(ny_tot)}

    w_harm = np.where((nx > 0) & (ny > 0), (nx * ny) / np.maximum(nx + ny, 1.0), nx + ny)
    kish_eff = float((w_harm.sum() ** 2) / np.maximum((w_harm ** 2).sum(), 1e-12))

    zx_bar = Zx.sum(axis=0) / nx_tot
    zy_bar = Zy.sum(axis=0) / ny_tot
    z_diff = zx_bar - zy_bar
    s1_d = np.abs(z_diff) ** 2
    r_nb_d, _ = narrowband_metrics(s1_d[:N_ON], s1_d[N_ON:])
    amp_x = float(abs(zx_bar[F0_IDX]))
    amp_y = float(abs(zy_bar[F0_IDX]))
    amp_diff = amp_x - amp_y
    ux = zx_bar[F0_IDX] / max(amp_x, 1e-18)
    proj_diff = float(np.real(z_diff[F0_IDX] * np.conj(ux)))
    phase_diff = wrap_deg(float(np.degrees(np.angle(zx_bar[F0_IDX])) - np.degrees(np.angle(zy_bar[F0_IDX]))))

    sw = rng.integers(0, 2, size=(n_perm, D)).astype(np.float64)
    pnx = np.maximum((1.0 - sw) @ nx + sw @ ny, 1.0)
    pny = np.maximum((1.0 - sw) @ ny + sw @ nx, 1.0)
    pzx = ((1.0 - sw) @ Zx + sw @ Zy) / pnx[:, None]
    pzy = ((1.0 - sw) @ Zy + sw @ Zx) / pny[:, None]
    v_sc = (1.0 / nx_tot + 1.0 / ny_tot) / (1.0 / pnx + 1.0 / pny)
    p_s1 = (np.abs(pzx - pzy) ** 2) * v_sc[:, None]
    p_fwer = float((1 + np.sum(np.max(p_s1[:, :N_ON], axis=1) >= float(np.max(s1_d[:N_ON])))) / (n_perm + 1))
    p_f0 = float((1 + np.sum(p_s1[:, F0_IDX] >= float(s1_d[F0_IDX]))) / (n_perm + 1))

    n_boot = 1000
    b_idx = rng.integers(0, D, size=(n_boot, D))
    b_amp_d = np.empty(n_boot, dtype=np.float64)
    b_z_abs = np.empty(n_boot, dtype=np.float64)
    zxf, zyf = Zx[:, F0_IDX], Zy[:, F0_IDX]
    for bi in range(n_boot):
        ix = b_idx[bi]
        bx = zxf[ix].sum() / max(nx[ix].sum(), 1.0)
        by = zyf[ix].sum() / max(ny[ix].sum(), 1.0)
        b_amp_d[bi] = abs(bx) - abs(by)
        b_z_abs[bi] = abs(bx - by)

    return {
        "paired_only": paired_only,
        "n_donors_contrast": D,
        "kish_N_donors_eff": round(kish_eff, 2),
        "n_x": int(nx_tot),
        "n_y": int(ny_tot),
        "amp_x_f0": round(amp_x, 5),
        "amp_y_f0": round(amp_y, 5),
        "amp_diff_x_minus_y": round(amp_diff, 5),
        "amp_diff_boot95_ci": [round(float(np.percentile(b_amp_d, 2.5)), 5), round(float(np.percentile(b_amp_d, 97.5)), 5)],
        "abs_delta_Z_f0": round(float(abs(z_diff[F0_IDX])), 5),
        "abs_delta_Z_boot95_ci": [round(float(np.percentile(b_z_abs, 2.5)), 5), round(float(np.percentile(b_z_abs, 97.5)), 5)],
        "proj_diff_along_x_phase": round(proj_diff, 5),
        "phase_diff_deg": round(phase_diff, 2),
        "R_nb_diff_curve": round(r_nb_d, 3),
        "p_FWER_donor_swap_1000": round(p_fwer, 5),
        "p_f0_donor_swap_1000": round(p_f0, 5),
        "s1_diff_spectrum_63": [round(float(x), 7) for x in s1_d],
    }


def evaluate_a1_arm_pair(
    ctx: DevChromatinContext,
    pos_x: dict[str, np.ndarray],
    don_x: dict[str, list[str]],
    pos_y: dict[str, np.ndarray],
    don_y: dict[str, list[str]],
    mask_radii: Sequence[int],
    seed: int = 5000,
    paired_only: bool = True,
) -> dict:
    """Evaluate A1 masked rank-12 and WW-SS for Arm X, Arm Y, and their donor-swap contrast."""
    out: dict = {}
    for M in mask_radii:
        dx12, dxww, dnx = _collect_a1_donor_sums(ctx, pos_x, don_x, M, seed=seed + M)
        dy12, dyww, dny = _collect_a1_donor_sums(ctx, pos_y, don_y, M, seed=seed + 100 + M)
        out[f"M{M}"] = {
            "X_rank12": _summarize_a1_from_donor_sums(dx12, dnx, seed=seed + 200 + M),
            "X_WW_SS": _summarize_a1_from_donor_sums(dxww, dnx, seed=seed + 250 + M),
            "Y_rank12": _summarize_a1_from_donor_sums(dy12, dny, seed=seed + 300 + M),
            "Y_WW_SS": _summarize_a1_from_donor_sums(dyww, dny, seed=seed + 350 + M),
            "contrast_rank12": compare_a1_donor_swap(dx12, dnx, dy12, dny, seed=seed + 400 + M, paired_only=paired_only),
            "contrast_WW_SS": compare_a1_donor_swap(dxww, dnx, dyww, dny, seed=seed + 450 + M, paired_only=paired_only),
        }
    return out


@dataclass
class A2DonorArmData:
    """Per-donor rotational [-73..+73] and translational [-150..+150] O/E sufficient stats."""

    name: str
    n_in_rot: int
    n_in_trans: int
    donors_rot_O: dict[str, np.ndarray]  # donor -> (147,)
    donors_trans_O: dict[str, np.ndarray]  # donor -> (301,)
    obs_4mer_rot: np.ndarray  # (256,)
    obs_7mer_rot: np.ndarray  # (16384,)
    obs_4mer_trans: np.ndarray  # (256,)
    E4_rot: np.ndarray  # (147,)
    E7_rot: np.ndarray  # (147,)
    E4_trans: np.ndarray  # (301,)
    Eflat_rot: np.ndarray  # (147,)
    r_rot_4mer: np.ndarray  # (147,)
    r_rot_7mer: np.ndarray  # (147,)
    r_trans_4mer: np.ndarray  # (301,)
    pos_by_c: dict[str, np.ndarray]


def collect_a2_arm_data(
    ctx: DevChromatinContext,
    name: str,
    pos_by_c: dict[str, np.ndarray],
    donors_by_c: dict[str, list[str]],
    event_weights_by_c: dict[str, np.ndarray] | None = None,
) -> A2DonorArmData:
    """Collect per-donor rotational (4mer + 7mer + flat) and translational (4mer) O/E arrays."""
    donors_rot_O: dict[str, np.ndarray] = {}
    donors_trans_O: dict[str, np.ndarray] = {}
    obs_4_rot = np.zeros(256, dtype=np.float64)
    obs_7_rot = np.zeros(16384, dtype=np.float64)
    obs_4_trans = np.zeros(256, dtype=np.float64)

    for c in sorted(ctx.guard.allowed_chroms):
        if not ctx.guard.allow_chrom(c):  # VERY FIRST GUARD
            continue
        dy = ctx.dyads_by_c[c]
        pts = pos_by_c.get(c, np.empty(0, dtype=np.int64))
        dons = donors_by_c.get(c, [])
        if dy.size == 0 or pts.size == 0:
            continue
        s_bytes = np.frombuffer(ctx.hg38_seqs[c].encode("ascii"), dtype=np.uint8)
        L_c = s_bytes.size
        wts = event_weights_by_c[c] if (event_weights_by_c is not None and c in event_weights_by_c) else np.ones(pts.size, dtype=np.float64)

        # 1. Rotational [-73..+73]: match exact audit3_vault_core searchsorted (idx-1, idx)
        idx = np.searchsorted(dy, pts)
        for cand_i in (idx - 1, idx):
            ok_i = (cand_i >= 0) & (cand_i < dy.size)
            if not np.any(ok_i):
                continue
            ci_v = cand_i[ok_i]
            p_v = pts[ok_i]
            w_v = wts[ok_i]
            d_orig_idx = np.flatnonzero(ok_i)
            diff = p_v - dy[ci_v]
            in_w = (diff >= -73) & (diff <= 73)
            if not np.any(in_w):
                continue
            p_hit = p_v[in_w]
            w_hit = w_v[in_w]
            db = (diff[in_w] + 73).astype(np.int64)
            src_i = d_orig_idx[in_w]
            for k_i in range(p_hit.size):
                don = dons[int(src_i[k_i])]
                arr_d = donors_rot_O.get(don)
                if arr_d is None:
                    arr_d = np.zeros(147, dtype=np.float64)
                    donors_rot_O[don] = arr_d
                arr_d[db[k_i]] += float(w_hit[k_i])

            # 4-mer at [p-1..p+2]
            ok_bounds4 = (p_hit >= 1) & (p_hit < L_c - 2)
            if np.any(ok_bounds4):
                ph4 = p_hit[ok_bounds4]
                wh4 = w_hit[ok_bounds4]
                b0 = BASE_ENC[s_bytes[ph4 - 1]]
                b1 = BASE_ENC[s_bytes[ph4]]
                b2 = BASE_ENC[s_bytes[ph4 + 1]]
                b3 = BASE_ENC[s_bytes[ph4 + 2]]
                ok4 = (b0 < 4) & (b1 < 4) & (b2 < 4) & (b3 < 4)
                if np.any(ok4):
                    k4 = (
                        b0[ok4].astype(np.int64) * 64
                        + b1[ok4].astype(np.int64) * 16
                        + b2[ok4].astype(np.int64) * 4
                        + b3[ok4].astype(np.int64)
                    )
                    obs_4_rot += np.bincount(k4, weights=wh4[ok4], minlength=256)

            # 7-mer at [p-3..p+3]
            ok_bounds7 = (p_hit >= 3) & (p_hit < L_c - 3)
            if np.any(ok_bounds7):
                ph7 = p_hit[ok_bounds7]
                wh7 = w_hit[ok_bounds7]
                k7 = np.zeros(ph7.size, dtype=np.int64)
                ok7 = np.ones(ph7.size, dtype=np.bool_)
                for off in range(-3, 4):
                    bo = BASE_ENC[s_bytes[ph7 + off]]
                    ok7 &= bo < 4
                    k7 = (k7 << 2) | np.minimum(bo, 3).astype(np.int64)
                if np.any(ok7):
                    obs_7_rot += np.bincount(k7[ok7], weights=wh7[ok7], minlength=16384)

        # 2. Translational [-150..+150]: exact nearest dyad
        signed_d, _ = nearest_dyad_signed_offset(pts, dy, max_abs=150)
        in_t = np.abs(signed_d) <= 150
        if np.any(in_t):
            pt = pts[in_t]
            wt = wts[in_t]
            dt = (signed_d[in_t] + 150).astype(np.int64)
            t_idx = np.flatnonzero(in_t)
            for k_i in range(pt.size):
                don = dons[int(t_idx[k_i])]
                arr_t = donors_trans_O.get(don)
                if arr_t is None:
                    arr_t = np.zeros(301, dtype=np.float64)
                    donors_trans_O[don] = arr_t
                arr_t[dt[k_i]] += float(wt[k_i])

            ok_bt = (pt >= 1) & (pt < L_c - 2)
            if np.any(ok_bt):
                pt4 = pt[ok_bt]
                wt4 = wt[ok_bt]
                b0 = BASE_ENC[s_bytes[pt4 - 1]]
                b1 = BASE_ENC[s_bytes[pt4]]
                b2 = BASE_ENC[s_bytes[pt4 + 1]]
                b3 = BASE_ENC[s_bytes[pt4 + 2]]
                ok4 = (b0 < 4) & (b1 < 4) & (b2 < 4) & (b3 < 4)
                if np.any(ok4):
                    k4 = (
                        b0[ok4].astype(np.int64) * 64
                        + b1[ok4].astype(np.int64) * 16
                        + b2[ok4].astype(np.int64) * 4
                        + b3[ok4].astype(np.int64)
                    )
                    obs_4_trans += np.bincount(k4, weights=wt4[ok4], minlength=256)

    O_rot_tot = np.sum(list(donors_rot_O.values()), axis=0) if donors_rot_O else np.zeros(147, dtype=np.float64)
    O_trans_tot = np.sum(list(donors_trans_O.values()), axis=0) if donors_trans_O else np.zeros(301, dtype=np.float64)
    n_rot = int(round(float(O_rot_tot.sum())))
    n_trans = int(round(float(O_trans_tot.sum())))

    P4_rot = ctx.m4_rot.astype(np.float64) / np.maximum(ctx.m4_rot.sum(axis=1, keepdims=True), 1.0)
    P7_rot = ctx.m7_rot.astype(np.float64) / np.maximum(ctx.m7_rot.sum(axis=1, keepdims=True), 1.0)
    P4_trans = ctx.m4_trans.astype(np.float64) / np.maximum(ctx.m4_trans.sum(axis=1, keepdims=True), 1.0)

    E4_rot = obs_4_rot @ P4_rot
    E7_rot = obs_7_rot @ P7_rot
    E4_trans = obs_4_trans @ P4_trans
    Eflat_rot = np.full(147, max(float(O_rot_tot.sum()), 1.0) / 147.0, dtype=np.float64)

    # Normalize E shapes so sum(E) == sum(O)
    if O_rot_tot.sum() > 0:
        E4_rot = E4_rot * (O_rot_tot.sum() / max(float(E4_rot.sum()), 1e-9))
        E7_rot = E7_rot * (O_rot_tot.sum() / max(float(E7_rot.sum()), 1e-9))
    if O_trans_tot.sum() > 0:
        E4_trans = E4_trans * (O_trans_tot.sum() / max(float(E4_trans.sum()), 1e-9))

    r4 = np.where(E4_rot > 0, O_rot_tot / np.maximum(E4_rot, 1e-9), 1.0)
    r7 = np.where(E7_rot > 0, O_rot_tot / np.maximum(E7_rot, 1e-9), 1.0)
    rt = np.where(E4_trans > 0, O_trans_tot / np.maximum(E4_trans, 1e-9), 1.0)

    return A2DonorArmData(
        name=name,
        n_in_rot=n_rot,
        n_in_trans=n_trans,
        donors_rot_O=donors_rot_O,
        donors_trans_O=donors_trans_O,
        obs_4mer_rot=obs_4_rot,
        obs_7mer_rot=obs_7_rot,
        obs_4mer_trans=obs_4_trans,
        E4_rot=E4_rot,
        E7_rot=E7_rot,
        E4_trans=E4_trans,
        Eflat_rot=Eflat_rot,
        r_rot_4mer=r4,
        r_rot_7mer=r7,
        r_trans_4mer=rt,
        pos_by_c=pos_by_c,
    )


def summarize_a2_single_arm(
    ctx: DevChromatinContext,
    arm: A2DonorArmData,
    phi_pred_mc: float | None = None,
    run_shift_null: bool = True,
    seed: int = 6101,
) -> dict:
    """Summarize single-arm A2 rotational (4mer & 7mer) and translational (core vs linker & SHL3.5)."""
    if arm.n_in_rot < 40 or len(arm.donors_rot_O) < 3:
        return {"name": arm.name, "n_in_rot": arm.n_in_rot, "n_donors_rot": len(arm.donors_rot_O)}

    rng = np.random.default_rng([2026, 12, 6, seed])
    donors = sorted(arm.donors_rot_O.keys())
    D = len(donors)
    O_mat = np.vstack([arm.donors_rot_O[d] for d in donors])
    w_d = O_mat.sum(axis=1)
    kish = float((w_d.sum() ** 2) / np.maximum((w_d ** 2).sum(), 1e-12))

    def _rot_metrics(E_vec: np.ndarray, do_boot: bool = True) -> dict:
        O_tot = O_mat.sum(axis=0)
        r_obs = O_tot / np.maximum(E_vec, 1e-9)
        z_obs = s1_coeffs((r_obs - 1.0)[None, :], T_BASE_147, ALL_FREQS, detrend=True)[0]
        s1_obs = np.abs(z_obs) ** 2
        r_nb, d_nb = narrowband_metrics(s1_obs[:N_ON], s1_obs[N_ON:])
        p_star = float(1.0 / ALL_FREQS[int(np.argmax(s1_obs[:N_ON]))])
        phi_rate = wrap_deg(float(-np.degrees(np.angle(z_obs[F0_IDX]))))
        amp_f0 = float(abs(z_obs[F0_IDX]) / DPSS0_COS_NORM_147)
        a_rot_in = float(np.real(z_obs[F0_IDX] * np.exp(1j * np.radians(180.0))))
        a_rot_out = float(np.real(z_obs[F0_IDX]))
        shl_mean, shl_l, shl_r, shl_exc = _compute_shl35_metric(r_obs, T_BASE_147)
        res_m: dict = {
            "P_star_bp": round(p_star, 3),
            "R_nb": round(r_nb, 3),
            "Delta_nb": round(d_nb, 5),
            "phi_rate_deg": round(phi_rate, 2),
            "approx_rel_rate_amp_f0": round(amp_f0, 4),
            "A_rot_OUT_0deg": round(a_rot_out, 4),
            "A_rot_IN_180deg": round(a_rot_in, 4),
            "shl35_excess": round(shl_exc, 4),
            "shl35_mean_OE": round(shl_mean, 4),
            "obs_max_on": round(float(np.max(s1_obs[:N_ON])), 5),
            "obs_s1_f0": round(float(s1_obs[F0_IDX]), 5),
        }
        if phi_pred_mc is not None:
            res_m["phi_pred_A1_MC_deg"] = round(phi_pred_mc, 2)
            res_m["phase_err_vs_A1_deg"] = round(wrap_deg(phi_rate - phi_pred_mc), 2)
            res_m["A_rot_vs_A1"] = round(float(np.real(z_obs[F0_IDX] * np.exp(1j * np.radians(phi_pred_mc)))), 4)
        if do_boot:
            B_all = _basis(T_BASE_147, ALL_FREQS, nw=1.0)
            n_boot = 1000
            e_shape = E_vec / max(float(E_vec.sum()), 1e-9)
            idx_mat = rng.integers(0, D, size=(n_boot, D))
            W_b = np.zeros((n_boot, D), dtype=np.float64)
            for bi in range(n_boot):
                W_b[bi] = np.bincount(idx_mat[bi], minlength=D)
            Ob = W_b @ O_mat
            Eb = np.maximum(Ob.sum(axis=1, keepdims=True) * e_shape[None, :], 1e-9)
            rb = Ob / Eb - 1.0
            zb = detrend_quad(rb, T_BASE_147) @ B_all
            phi_b = np.array([wrap_deg(float(-np.degrees(np.angle(zv)))) for zv in zb[:, F0_IDX]])
            amp_b = np.abs(zb[:, F0_IDX]) / DPSS0_COS_NORM_147
            phi_ci, phi_se = circular_phase_ci_deg(phi_rate, phi_b)
            res_m["phi_rate_boot95_ci_deg"] = phi_ci
            res_m["phi_rate_se_deg"] = phi_se
            res_m["amp_f0_boot95_ci"] = [round(float(np.percentile(amp_b, 2.5)), 4), round(float(np.percentile(amp_b, 97.5)), 4)]
        return res_m

    m4_res = _rot_metrics(arm.E4_rot, do_boot=True)
    m7_res = _rot_metrics(arm.E7_rot, do_boot=True)
    mflat_res = _rot_metrics(arm.Eflat_rot, do_boot=False)

    if run_shift_null:
        sh_res = ctx.shift_cache.run_exact_shift_perms(
            arm.pos_by_c,
            arm.obs_4mer_rot,
            float(m4_res["obs_max_on"]),
            float(m4_res["obs_s1_f0"]),
            n_perm=1000,
            seed=seed + 90,
        )
    else:
        sh_res = {}

    # Translational metrics [-150..+150]
    trans_res = _summarize_trans_single(arm, seed=seed + 500)

    return {
        "name": arm.name,
        "n_in_rot": arm.n_in_rot,
        "n_donors_rot": D,
        "kish_N_donors_eff": round(kish, 2),
        "rot_4mer": m4_res,
        "rot_7mer": m7_res,
        "rot_flat_unconditioned": mflat_res,
        "shift_null_4mer": sh_res,
        "translational": trans_res,
    }


def _summarize_trans_single(arm: A2DonorArmData, seed: int = 6601) -> dict:
    donors = sorted(arm.donors_trans_O.keys())
    D = len(donors)
    if D < 3 or arm.n_in_trans < 40:
        return {"n_in_trans": arm.n_in_trans, "n_donors_trans": D}
    rng = np.random.default_rng([2026, 12, 6, seed])
    O_mat = np.vstack([arm.donors_trans_O[d] for d in donors])
    O_tot = O_mat.sum(axis=0)
    e_shape = arm.E4_trans / max(float(arm.E4_trans.sum()), 1e-9)
    r_t = O_tot / np.maximum(arm.n_in_trans * e_shape, 1e-9)

    core_in_oe = float(np.mean(r_t[ZONE_CORE_INNER]))
    core_full_oe = float(np.mean(r_t[ZONE_CORE_FULL]))
    shl35_oe = float(np.mean(r_t[ZONE_SHL35]))
    linker_oe = float(np.mean(r_t[ZONE_LINKER]))
    log2_cl = float(np.log2(max(core_in_oe, 1e-6) / max(linker_oe, 1e-6)))

    n_boot = 1000
    idx_mat = rng.integers(0, D, size=(n_boot, D))
    b_log2 = np.empty(n_boot, dtype=np.float64)
    b_shl = np.empty(n_boot, dtype=np.float64)
    for bi in range(n_boot):
        Ob = O_mat[idx_mat[bi]].sum(axis=0)
        rb = Ob / np.maximum(Ob.sum() * e_shape, 1e-9)
        b_log2[bi] = np.log2(max(float(np.mean(rb[ZONE_CORE_INNER])), 1e-6) / max(float(np.mean(rb[ZONE_LINKER])), 1e-6))
        b_shl[bi] = float(np.mean(rb[ZONE_SHL35]))

    return {
        "n_in_trans": arm.n_in_trans,
        "n_donors_trans": D,
        "core_inner_OE": round(core_in_oe, 4),
        "core_full_OE": round(core_full_oe, 4),
        "shl35_OE": round(shl35_oe, 4),
        "shl35_OE_boot95_ci": [round(float(np.percentile(b_shl, 2.5)), 4), round(float(np.percentile(b_shl, 97.5)), 4)],
        "linker_OE": round(linker_oe, 4),
        "log2_core_vs_linker": round(log2_cl, 4),
        "log2_core_vs_linker_boot95_ci": [round(float(np.percentile(b_log2, 2.5)), 4), round(float(np.percentile(b_log2, 97.5)), 4)],
    }


def compare_a2_donor_swap(
    arm_x: A2DonorArmData,
    arm_y: A2DonorArmData,
    use_7mer: bool = True,
    n_perm: int = 1000,
    seed: int = 7101,
    paired_only: bool = True,
) -> dict:
    """Within-cohort donor-cluster paired swap contrast in A2 (rotational + translational)."""
    if paired_only:
        donors_r = sorted(set(arm_x.donors_rot_O.keys()) & set(arm_y.donors_rot_O.keys()))
        donors_t = sorted(set(arm_x.donors_trans_O.keys()) & set(arm_y.donors_trans_O.keys()))
    else:
        donors_r = sorted(set(arm_x.donors_rot_O.keys()) | set(arm_y.donors_rot_O.keys()))
        donors_t = sorted(set(arm_x.donors_trans_O.keys()) | set(arm_y.donors_trans_O.keys()))

    Dr = len(donors_r)
    if Dr < 5:
        return {"n_donors_rot_contrast": Dr, "paired_only": paired_only}

    rng = np.random.default_rng([2026, 12, 6, seed])
    z147 = np.zeros(147, dtype=np.float64)
    Ox = np.vstack([arm_x.donors_rot_O.get(d, z147) for d in donors_r])
    Oy = np.vstack([arm_y.donors_rot_O.get(d, z147) for d in donors_r])
    nx = Ox.sum(axis=1)
    ny = Oy.sum(axis=1)
    nx_tot = max(float(nx.sum()), 1.0)
    ny_tot = max(float(ny.sum()), 1.0)
    if nx_tot < 40 or ny_tot < 40:
        return {"n_donors_rot_contrast": Dr, "n_x_rot": int(nx_tot), "n_y_rot": int(ny_tot)}

    w_h = np.where((nx > 0) & (ny > 0), (nx * ny) / np.maximum(nx + ny, 1.0), nx + ny)
    kish_eff = float((w_h.sum() ** 2) / np.maximum((w_h ** 2).sum(), 1e-12))

    Ex_raw = arm_x.E7_rot if use_7mer else arm_x.E4_rot
    Ey_raw = arm_y.E7_rot if use_7mer else arm_y.E4_rot
    ex_shape = Ex_raw / max(float(Ex_raw.sum()), 1e-9)
    ey_shape = Ey_raw / max(float(Ey_raw.sum()), 1e-9)
    e_pool = 0.5 * (ex_shape + ey_shape)

    Ox_tot = Ox.sum(axis=0)
    Oy_tot = Oy.sum(axis=0)
    rx = Ox_tot / np.maximum(nx_tot * ex_shape, 1e-9)
    ry = Oy_tot / np.maximum(ny_tot * ey_shape, 1e-9)
    r_diff = rx - ry

    zx = s1_coeffs((rx - 1.0)[None, :], T_BASE_147, ALL_FREQS, detrend=True)[0]
    zy = s1_coeffs((ry - 1.0)[None, :], T_BASE_147, ALL_FREQS, detrend=True)[0]
    zd = zx - zy
    s1_d = np.abs(zd) ** 2
    r_nb_d, _ = narrowband_metrics(s1_d[:N_ON], s1_d[N_ON:])
    phi_x = wrap_deg(float(-np.degrees(np.angle(zx[F0_IDX]))))
    phi_y = wrap_deg(float(-np.degrees(np.angle(zy[F0_IDX]))))
    phi_diff = wrap_deg(phi_x - phi_y)
    amp_x = float(abs(zx[F0_IDX]) / DPSS0_COS_NORM_147)
    amp_y = float(abs(zy[F0_IDX]) / DPSS0_COS_NORM_147)
    amp_diff = amp_x - amp_y
    abs_dz = float(abs(zd[F0_IDX]) / DPSS0_COS_NORM_147)
    ux = zx[F0_IDX] / max(float(abs(zx[F0_IDX])), 1e-18)
    proj_diff = float(np.real(zd[F0_IDX] * np.conj(ux)) / DPSS0_COS_NORM_147)

    # Variance-stabilized donor-cluster swaps
    sw = rng.integers(0, 2, size=(n_perm, Dr)).astype(np.float64)
    Px = (1.0 - sw) @ Ox + sw @ Oy
    Py = (1.0 - sw) @ Oy + sw @ Ox
    pnx = np.maximum(Px.sum(axis=1, keepdims=True), 1.0)
    pny = np.maximum(Py.sum(axis=1, keepdims=True), 1.0)
    p_rdiff = (Px / np.maximum(pnx * e_pool[None, :], 1e-9)) - (Py / np.maximum(pny * e_pool[None, :], 1e-9))
    v_sc = (1.0 / nx_tot + 1.0 / ny_tot) / (1.0 / pnx[:, 0] + 1.0 / pny[:, 0])
    p_s1 = (np.abs(s1_coeffs(p_rdiff, T_BASE_147, ALL_FREQS, detrend=True)) ** 2) * v_sc[:, None]
    p_fwer = float((1 + np.sum(np.max(p_s1[:, :N_ON], axis=1) >= float(np.max(s1_d[:N_ON])))) / (n_perm + 1))
    p_f0 = float((1 + np.sum(p_s1[:, F0_IDX] >= float(s1_d[F0_IDX]))) / (n_perm + 1))

    # 1,000 donor-cluster bootstraps
    B_f0 = _basis(T_BASE_147, np.array([F0]), nw=1.0)[:, 0]
    n_boot = 1000
    W_b = np.zeros((n_boot, Dr), dtype=np.float64)
    idx_mat = rng.integers(0, Dr, size=(n_boot, Dr))
    for bi in range(n_boot):
        W_b[bi] = np.bincount(idx_mat[bi], minlength=Dr)
    Box = W_b @ Ox
    Boy = W_b @ Oy
    Brx = Box / np.maximum(Box.sum(axis=1, keepdims=True) * ex_shape[None, :], 1e-9) - 1.0
    Bry = Boy / np.maximum(Boy.sum(axis=1, keepdims=True) * ey_shape[None, :], 1e-9) - 1.0
    bzx = detrend_quad(Brx, T_BASE_147) @ B_f0
    bzy = detrend_quad(Bry, T_BASE_147) @ B_f0
    b_amp_d = (np.abs(bzx) - np.abs(bzy)) / DPSS0_COS_NORM_147
    b_abs_dz = np.abs(bzx - bzy) / DPSS0_COS_NORM_147
    b_proj = np.real((bzx - bzy) * np.conj(ux)) / DPSS0_COS_NORM_147

    # Translational donor-cluster swap contrast [-150..+150]
    trans_contrast = _compare_trans_donor_swap(arm_x, arm_y, donors_t, n_perm=n_perm, rng=rng)

    return {
        "conditioning": "7mer" if use_7mer else "4mer",
        "paired_only": paired_only,
        "n_donors_rot_contrast": Dr,
        "kish_N_donors_eff": round(kish_eff, 2),
        "n_x_rot": int(nx_tot),
        "n_y_rot": int(ny_tot),
        "phi_x_deg": round(phi_x, 2),
        "phi_y_deg": round(phi_y, 2),
        "phi_diff_deg": round(phi_diff, 2),
        "amp_x_f0": round(amp_x, 4),
        "amp_y_f0": round(amp_y, 4),
        "amp_diff_x_minus_y": round(amp_diff, 4),
        "amp_diff_boot95_ci": [round(float(np.percentile(b_amp_d, 2.5)), 4), round(float(np.percentile(b_amp_d, 97.5)), 4)],
        "abs_delta_Z_norm_f0": round(abs_dz, 4),
        "abs_delta_Z_boot95_ci": [round(float(np.percentile(b_abs_dz, 2.5)), 4), round(float(np.percentile(b_abs_dz, 97.5)), 4)],
        "proj_diff_along_x_phase": round(proj_diff, 4),
        "proj_diff_boot95_ci": [round(float(np.percentile(b_proj, 2.5)), 4), round(float(np.percentile(b_proj, 97.5)), 4)],
        "R_nb_diff_curve": round(r_nb_d, 3),
        "p_FWER_donor_swap_1000": round(p_fwer, 5),
        "p_f0_donor_swap_1000": round(p_f0, 5),
        "translational_contrast": trans_contrast,
    }


def _compare_trans_donor_swap(
    arm_x: A2DonorArmData,
    arm_y: A2DonorArmData,
    donors_t: list[str],
    n_perm: int,
    rng: np.random.Generator,
) -> dict:
    Dt = len(donors_t)
    if Dt < 5:
        return {"n_donors_trans_contrast": Dt}
    z301 = np.zeros(301, dtype=np.float64)
    Ox = np.vstack([arm_x.donors_trans_O.get(d, z301) for d in donors_t])
    Oy = np.vstack([arm_y.donors_trans_O.get(d, z301) for d in donors_t])
    nx_tot = max(float(Ox.sum()), 1.0)
    ny_tot = max(float(Oy.sum()), 1.0)
    if nx_tot < 40 or ny_tot < 40:
        return {"n_donors_trans_contrast": Dt, "n_x_trans": int(nx_tot), "n_y_trans": int(ny_tot)}

    ex_s = arm_x.E4_trans / max(float(arm_x.E4_trans.sum()), 1e-9)
    ey_s = arm_y.E4_trans / max(float(arm_y.E4_trans.sum()), 1e-9)
    e_pool = 0.5 * (ex_s + ey_s)
    rx = Ox.sum(axis=0) / np.maximum(nx_tot * ex_s, 1e-9)
    ry = Oy.sum(axis=0) / np.maximum(ny_tot * ey_s, 1e-9)

    lcl_x = float(np.log2(max(float(np.mean(rx[ZONE_CORE_INNER])), 1e-6) / max(float(np.mean(rx[ZONE_LINKER])), 1e-6)))
    lcl_y = float(np.log2(max(float(np.mean(ry[ZONE_CORE_INNER])), 1e-6) / max(float(np.mean(ry[ZONE_LINKER])), 1e-6)))
    delta_lcl = lcl_x - lcl_y
    shl_x = float(np.mean(rx[ZONE_SHL35]))
    shl_y = float(np.mean(ry[ZONE_SHL35]))
    delta_shl = shl_x - shl_y

    sw = rng.integers(0, 2, size=(n_perm, Dt)).astype(np.float64)
    Px = (1.0 - sw) @ Ox + sw @ Oy
    Py = (1.0 - sw) @ Oy + sw @ Ox
    pnx = np.maximum(Px.sum(axis=1), 1.0)
    pny = np.maximum(Py.sum(axis=1), 1.0)
    prx = Px / np.maximum(pnx[:, None] * e_pool[None, :], 1e-9)
    pry = Py / np.maximum(pny[:, None] * e_pool[None, :], 1e-9)
    plcl_x = np.log2(np.maximum(prx[:, ZONE_CORE_INNER].mean(axis=1), 1e-6) / np.maximum(prx[:, ZONE_LINKER].mean(axis=1), 1e-6))
    plcl_y = np.log2(np.maximum(pry[:, ZONE_CORE_INNER].mean(axis=1), 1e-6) / np.maximum(pry[:, ZONE_LINKER].mean(axis=1), 1e-6))
    sd_sc = np.sqrt((1.0 / nx_tot + 1.0 / ny_tot) / (1.0 / pnx + 1.0 / pny))
    p_dlcl = (plcl_x - plcl_y) * sd_sc
    p_dshl = (prx[:, ZONE_SHL35].mean(axis=1) - pry[:, ZONE_SHL35].mean(axis=1)) * sd_sc

    p_lcl = float((1 + np.sum(np.abs(p_dlcl) >= abs(delta_lcl))) / (n_perm + 1))
    p_shl = float((1 + np.sum(np.abs(p_dshl) >= abs(delta_shl))) / (n_perm + 1))

    n_boot = 1000
    W_b = np.zeros((n_boot, Dt), dtype=np.float64)
    idx_mat = rng.integers(0, Dt, size=(n_boot, Dt))
    for bi in range(n_boot):
        W_b[bi] = np.bincount(idx_mat[bi], minlength=Dt)
    Box = W_b @ Ox
    Boy = W_b @ Oy
    brx = Box / np.maximum(Box.sum(axis=1, keepdims=True) * ex_s[None, :], 1e-9)
    bry = Boy / np.maximum(Boy.sum(axis=1, keepdims=True) * ey_s[None, :], 1e-9)
    b_dlcl = np.log2(np.maximum(brx[:, ZONE_CORE_INNER].mean(axis=1), 1e-6) / np.maximum(brx[:, ZONE_LINKER].mean(axis=1), 1e-6)) - np.log2(
        np.maximum(bry[:, ZONE_CORE_INNER].mean(axis=1), 1e-6) / np.maximum(bry[:, ZONE_LINKER].mean(axis=1), 1e-6)
    )
    b_dshl = brx[:, ZONE_SHL35].mean(axis=1) - bry[:, ZONE_SHL35].mean(axis=1)

    return {
        "n_donors_trans_contrast": Dt,
        "n_x_trans": int(nx_tot),
        "n_y_trans": int(ny_tot),
        "log2_core_linker_x": round(lcl_x, 4),
        "log2_core_linker_y": round(lcl_y, 4),
        "delta_log2_core_linker_x_minus_y": round(delta_lcl, 4),
        "delta_log2_core_linker_boot95_ci": [round(float(np.percentile(b_dlcl, 2.5)), 4), round(float(np.percentile(b_dlcl, 97.5)), 4)],
        "p_core_linker_donor_swap_1000": round(p_lcl, 5),
        "shl35_OE_x": round(shl_x, 4),
        "shl35_OE_y": round(shl_y, 4),
        "delta_shl35_OE": round(delta_shl, 4),
        "delta_shl35_OE_boot95_ci": [round(float(np.percentile(b_dshl, 2.5)), 4), round(float(np.percentile(b_dshl, 97.5)), 4)],
        "p_shl35_donor_swap_1000": round(p_shl, 5),
    }


def run_oracle_fail_checks(ctx: DevChromatinContext, seed: int = 9901) -> dict:
    """Explicitly prove safeguards are load-bearing:
      1. Unmasked A1 (M=0) on sequences carrying an artificial central motif at [-5..+5] fails
         (injects spurious 10.3 bp leak), whereas M=12 masking cancels it cleanly.
      2. Unconditioned A2 (flat expectation) on pure AT/GC-biased random DEV genomic positions
         fails calibration, whereas 4-mer/7-mer conditioning stays flat.
      3. Naive event-level permutation on donor-concentrated unbalanced draws fails calibration
         under heavy donor clustering, whereas donor-cluster swap holds nominal rate.
    """
    rng = np.random.default_rng([2026, 12, 6, seed])
    # Oracle 1: Unmasked (M=0) vs Masked (M=12) on planted central 10.3-bp-aligned motif [-5..+5]
    n_seq = 5000
    seqs = rng.integers(0, 4, size=(n_seq, 147), dtype=np.uint8)
    # Plant rigid AT-rich motif at central indices 68..79 (t in [-5..+5]) with zero signal outside
    seqs[:, 68:79] = np.array([0, 3, 0, 3, 0, 3, 1, 2, 1, 2, 0], dtype=np.uint8)
    P_m0 = build_masked_gls_matrix(T_STEP_146, ALL_FREQS, mask_radius=0.0, taper="dpss")
    m_test = 12 if 12 in ctx.gls_matrices else max(ctx.gls_matrices.keys())
    P_m12 = ctx.gls_matrices[m_test]
    w12_m12 = ctx.mouse_templates[m_test]["w12"].conj()
    # Evaluate SAME WW-SS projection at M=0 vs M=12, plus rank-12 at M=12
    ww_vec = np.zeros(16, dtype=np.complex128)
    for i in (0, 3, 12, 15):
        ww_vec[i] = 1.0
    for i in (5, 6, 9, 10):
        ww_vec[i] = -1.0
    z_m0_ww = np.tensordot(dinuc16_gls_batch(seqs, P_m0), ww_vec, axes=([1], [0]))[:, F0_IDX]
    z_m12_ww = np.tensordot(dinuc16_gls_batch(seqs, P_m12), ww_vec, axes=([1], [0]))[:, F0_IDX]
    z_m12_r12 = np.tensordot(dinuc16_gls_batch(seqs, P_m12), w12_m12, axes=([1], [0]))[:, F0_IDX]
    amp_m0 = float(abs(z_m0_ww.mean()))
    amp_m12 = float(abs(z_m12_ww.mean()))
    snr_m0 = float(abs(z_m0_ww.mean()) / max(z_m0_ww.std() / np.sqrt(n_seq), 1e-12))
    snr_m12 = float(abs(z_m12_r12.mean()) / max(z_m12_r12.std() / np.sqrt(n_seq), 1e-12))

    # Oracle 2: Flat E vs 4-mer E on AT-biased (WW-enriched) masked DEV genomic sites (chr22)
    c_test = "chr22"
    s_c = ctx.hg38_seqs[c_test]
    wm_idx = np.flatnonzero(ctx.win_ok[c_test])
    s_bytes = np.frombuffer(s_c.encode("ascii"), dtype=np.uint8)
    b0 = BASE_ENC[s_bytes[wm_idx]]
    b1 = BASE_ENC[s_bytes[wm_idx + 1]]
    is_ww = ((b0 == 0) | (b0 == 3)) & ((b1 == 0) | (b1 == 3))
    ww_sites = wm_idx[is_ww]
    if ww_sites.size > 15000:
        ww_sites = rng.choice(ww_sites, size=15000, replace=False)
        ww_sites.sort()
    don_fake = [f"D_{i % 20}" for i in range(ww_sites.size)]
    arm_oracle = collect_a2_arm_data(ctx, "oracle_ww_sites", {c_test: ww_sites}, {c_test: don_fake})
    o_sum = summarize_a2_single_arm(ctx, arm_oracle, run_shift_null=False, seed=seed + 10)
    r_nb_flat = float(o_sum["rot_flat_unconditioned"]["R_nb"])
    r_nb_4mer = float(o_sum["rot_4mer"]["R_nb"])
    r_nb_7mer = float(o_sum["rot_7mer"]["R_nb"])

    # Oracle 3: Donor-clustered false positive under naive event shuffle vs donor-cluster swap
    D = 20
    n_rep = 200
    fp_naive = fp_donor = 0
    for _ in range(n_rep):
        # 20 donors with 10x size imbalance & realistic donor-level phase noise
        n_per_d = np.array([200 if i < 2 else 10 for i in range(D)], dtype=np.float64)
        # Draw two arms from SAME donor distribution with zero true difference, but donor-correlated noise
        ex = (rng.normal(0.0, 0.25, size=D) + 1j * rng.normal(0.0, 0.25, size=D)) * n_per_d
        ey = (rng.normal(0.0, 0.25, size=D) + 1j * rng.normal(0.0, 0.25, size=D)) * n_per_d
        diff_obs = abs(ex.sum() / n_per_d.sum() - ey.sum() / n_per_d.sum())
        # Naive event-level SE ignores donor clustering
        se_naive = np.sqrt(0.125 / n_per_d.sum() * 2.0)
        if diff_obs / se_naive > 1.96:
            fp_naive += 1
        # Donor swap
        sw = rng.integers(0, 2, size=(200, D))
        p_d = np.abs(((1 - sw) @ ex + sw @ ey) / n_per_d.sum() - ((1 - sw) @ ey + sw @ ex) / n_per_d.sum())
        if (1 + np.sum(p_d >= diff_obs)) / 201.0 <= 0.05:
            fp_donor += 1

    return {
        "oracle1_central_motif_leak": {
            "mask_radius_tested": m_test,
            "unmasked_M0_ww_amp_f0": round(amp_m0, 5),
            "masked_M12_ww_amp_f0": round(amp_m12, 5),
            "unmasked_M0_snr_z": round(snr_m0, 2),
            "masked_M12_rank12_snr_z": round(snr_m12, 2),
            "oracle_fails_without_mask": bool(snr_m0 > 5.0 and amp_m0 > 0.05 and amp_m12 < 0.01 and snr_m12 < 2.5),
        },
        "oracle2_flat_E_vs_conditioned": {
            "flat_E_R_nb": r_nb_flat,
            "cond_4mer_R_nb": r_nb_4mer,
            "cond_7mer_R_nb": r_nb_7mer,
            "flat_E_amp_f0": o_sum["rot_flat_unconditioned"]["approx_rel_rate_amp_f0"],
            "cond_7mer_amp_f0": o_sum["rot_7mer"]["approx_rel_rate_amp_f0"],
            "oracle_fails_without_kmer_cond": bool(o_sum["rot_flat_unconditioned"]["approx_rel_rate_amp_f0"] > o_sum["rot_7mer"]["approx_rel_rate_amp_f0"]),
        },
        "oracle3_naive_vs_donor_swap_fpr": {
            "naive_event_level_fpr": round(fp_naive / n_rep, 4),
            "donor_cluster_swap_fpr": round(fp_donor / n_rep, 4),
            "oracle_fails_without_donor_clustering": bool((fp_naive / n_rep) > 0.25 and (fp_donor / n_rep) <= 0.10),
        },
    }
