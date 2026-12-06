"""Gate 0 Arm B — Chromatin Geometry of REV1 (SBS13 C>G) vs SBS13 C>A vs SBS2 C>T Bypass (DEV Only).

Enforces ChromatinRepairSplitGuard(("DEV",)) as the VERY FIRST statement in every parser loop.
Zero new downloads: reuses PCAWG MAF + SigProfiler posteriors + HeLa_S3 RFD + WEFT-Phase-MC.

Evaluates on strict DEV intersection (weft-phase DEV chroms x 03_weft_repair PCAWG discovery donors):
  - Three canonical APOBEC TCN arms (P >= 0.70):
      1. SBS13_CG (REV1 dCMP-transferase bypass)
      2. SBS13_CA (non-REV1 AP-site bypass)
      3. SBS2_CT  (replicative bypass across uracil)
  - Measurements:
      - A1 masked rank-12 (M = 6 bp and M = 10 bp, masking +2..+8!) + WW-SS baseline
      - A2 physical GSE296340 (-1 bp) rotational (4-mer + 7-mer) & translational [-150..+150]
      - Within-tumor paired donor-cluster swap contrasts:
          SBS13_CG vs SBS2_CT, SBS13_CG vs SBS13_CA, SBS13_CA vs SBS2_CT
      - Controls: TCN-trinucleotide-reweighted matching, kataegis-free pooled 200-bp thinning,
        YTCA (A3A) vs RTCA (A3B), and HeLa_S3 RFD lagging vs leading strand.

Outputs: results/gate0_armB_summary.json
"""

from __future__ import annotations

import csv
import json
import subprocess
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from src.chromatin_core import (  # noqa: E402
    ALL_FREQS,
    N_ON,
    T_BASE_147,
    T_TRANS_301,
    collect_a2_arm_data,
    compare_a2_donor_swap,
    evaluate_a1_arm_pair,
    load_dev_chromatin_context,
    run_oracle_fail_checks,
    summarize_a2_single_arm,
    summarize_power_and_donors,
    thin_events_per_donor,
)
from src.split_guard import ChromatinRepairSplitGuard, load_split_guard, normalize_chrom  # noqa: E402

SHARED = Path("/home/oliver/data/weft_shared")
PCAWG_MAF = SHARED / "pcawg" / "final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz"
PROB_CSV = SHARED / "pcawg" / "SigProfilier_PCAWG_WGS_probabilities_SBS.csv"
SAMPLE_SHEET = SHARED / "pcawg" / "pcawg_sample_sheet.tsv"
HELA_RFD_BW = Path("/home/oliver/code/weft-hillclimb/scratch/03_weft_repair/okseq_rfd/HeLa_S3_RFD.bw")
OUT_JSON = REPO_ROOT / "results" / "gate0_armB_summary.json"

COMP = str.maketrans("ACGTacgt", "TGCAtgca")
TCN_TRIS = ("TCA", "TCT", "TCC", "TCG")


def _load_armB_lookups(guard: ChromatinRepairSplitGuard) -> tuple[dict[str, str], dict[tuple[str, str, str], int]]:
    """Return DEV aliquot_id -> specimen_id and (specimen_id, mut_type, tri) -> sig_code (0=SBS2, 1=SBS13)."""
    ali_to_spec: dict[str, str] = {}
    dev_specs: set[str] = set()
    with SAMPLE_SHEET.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            did = row["icgc_donor_id"].strip()
            if not guard.allow_armB_pcawg_donor(did):  # FIRST GUARD
                continue
            aid = row["aliquot_id"].strip()
            sid = row["icgc_specimen_id"].strip()
            ali_to_spec[aid] = sid
            dev_specs.add(sid)

    prob_df = pd.read_csv(PROB_CSV)
    prob_df = prob_df[prob_df["Sample"].isin(dev_specs)].reset_index(drop=True)
    p2 = prob_df["SBS2"].to_numpy(dtype=np.float64)
    p13 = prob_df["SBS13"].to_numpy(dtype=np.float64)
    samps = prob_df["Sample"].to_numpy()
    mtypes = prob_df["Mutation Type"].to_numpy()
    msubs = prob_df["Mutation Subtype"].to_numpy()

    assign: dict[tuple[str, str, str], int] = {}
    for idx in np.flatnonzero((p2 >= 0.70) | (p13 >= 0.70)):
        mt = str(mtypes[idx])
        if not mt.startswith("C>"):
            continue
        if p2[idx] >= 0.70:
            assign[(str(samps[idx]), mt, str(msubs[idx]))] = 0
        elif p13[idx] >= 0.70:
            assign[(str(samps[idx]), mt, str(msubs[idx]))] = 1
    return ali_to_spec, assign


def _annotate_hela_rfd(chroms: list[str], pos0: np.ndarray, ref_is_c: np.ndarray) -> np.ndarray:
    """Annotate oriented HeLa OK-Seq RFD (+1 lagging template, -1 leading template) on hg19."""
    bw = pyBigWig.open(str(HELA_RFD_BW))
    bw_chroms = bw.chroms()
    vals = np.full(pos0.size, np.nan, dtype=np.float64)
    by_c: dict[str, list[int]] = defaultdict(list)
    for i, c in enumerate(chroms):
        by_c[c].append(i)
    for c, idxs in by_c.items():
        if c not in bw_chroms:
            continue
        ivs = bw.intervals(c)
        if not ivs:
            continue
        starts = np.fromiter((iv[0] for iv in ivs), dtype=np.int64, count=len(ivs))
        ends = np.fromiter((iv[1] for iv in ivs), dtype=np.int64, count=len(ivs))
        scores = np.fromiter((iv[2] for iv in ivs), dtype=np.float64, count=len(ivs))
        scores = np.where(np.abs(scores) <= 1.0 + 1e-6, scores, np.nan)
        ia = np.array(idxs, dtype=np.int64)
        pa = pos0[ia]
        k = np.searchsorted(starts, pa, side="right") - 1
        ok = (k >= 0) & (pa < bw_chroms[c])
        kv = k[ok]
        in_iv = pa[ok] < ends[kv]
        vals[ia[ok][in_iv]] = scores[kv[in_iv]]
    bw.close()
    return np.where(ref_is_c, vals, -vals)


def _extract_dev_apobec_snvs(guard: ChromatinRepairSplitGuard) -> tuple[list[tuple], dict]:
    """Stream PCAWG MAF strictly on DEV donors & DEV chroms, returning deduplicated APOBEC TCN SNVs."""
    ali_to_spec, assign = _load_armB_lookups(guard)
    guard_counts = Counter()
    seen: set[tuple[str, int, str, str]] = set()
    records: list[tuple] = []

    print("[armB] Streaming PCAWG MAF (DEV discovery donors & DEV chroms only)...", flush=True)
    proc = subprocess.Popen(["gzip", "-dc", str(PCAWG_MAF)], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    assert proc.stdout is not None
    hdr = proc.stdout.readline().rstrip("\r\n").split("\t")
    col = {n: i for i, n in enumerate(hdr)}
    i_don, i_chr, i_pos = col["Donor_ID"], col["Chromosome"], col["Start_position"]
    i_vt, i_ref, i_alt = col["Variant_Type"], col["Reference_Allele"], col["Tumor_Seq_Allele2"]
    i_tsb, i_ctx = col["Tumor_Sample_Barcode"], col["ref_context"]
    i_ox, i_rm, i_ni, i_rmsk = col["i_OXOGFAIL"], col["i_REMAPFAIL"], col["i_snv_near_indel"], col["i_repeat_masker"]

    for line in proc.stdout:
        ps = line.rstrip("\r\n").split("\t")
        donor_id = ps[i_don]
        # FIRST STATEMENT: dual vault exclusion guard
        if not guard.allow_armB_pcawg_donor(donor_id):
            guard_counts["non_dev_donor_skipped"] += 1
            continue
        chrom = normalize_chrom(ps[i_chr])
        if not guard.allow_chrom(chrom):
            guard_counts["non_dev_chrom_skipped"] += 1
            continue
        if ps[i_vt] != "SNP":
            continue
        if ps[i_ox] == "True" or ps[i_rm] == "True" or ps[i_ni] == "True":
            continue
        if ps[i_rmsk] not in ("", "NA", "False", "None"):
            continue
        spec = ali_to_spec.get(ps[i_tsb])
        if spec is None:
            continue
        ref, alt = ps[i_ref], ps[i_alt]
        if len(ref) != 1 or len(alt) != 1 or ref == alt:
            continue
        ctx = ps[i_ctx].upper()
        if len(ctx) != 21 or "N" in ctx:
            continue
        if ref == "C":
            mtype = f"C>{alt}"
            seq21 = ctx
            ref_is_c = True
        elif ref == "G":
            mtype = f"C>{alt.translate(COMP)}"
            seq21 = ctx[::-1].translate(COMP)
            ref_is_c = False
        else:
            continue
        if mtype not in ("C>T", "C>G", "C>A"):
            continue
        tri = seq21[9:12]
        if tri not in TCN_TRIS:
            continue
        sig_id = assign.get((spec, mtype, tri))
        if sig_id is None:
            continue
        if sig_id == 0 and mtype == "C>T":
            arm = "SBS2_CT"
        elif sig_id == 1 and mtype == "C>G":
            arm = "SBS13_CG"
        elif sig_id == 1 and mtype == "C>A":
            arm = "SBS13_CA"
        else:
            continue

        pos0 = int(ps[i_pos]) - 1
        skey = (chrom, pos0, alt, donor_id)
        if skey in seen:
            continue
        seen.add(skey)
        base_m2 = seq21[8]
        a3_ctx = "YTCA" if (tri == "TCA" and base_m2 in ("C", "T")) else ("RTCA" if (tri == "TCA" and base_m2 in ("A", "G")) else "OTHER_TCN")
        records.append((chrom, pos0, donor_id, ref, arm, tri, a3_ctx, ref_is_c))
        guard_counts["dev_apobec_snvs_raw"] += 1
    proc.wait()

    return records, dict(guard_counts)


def _lift_filter_subset(
    ctx,
    records: list[tuple],
    rfd_vals: np.ndarray,
    seed: int = 800,
) -> tuple[dict[str, dict], dict[str, dict], dict]:
    """Lift hg19 -> hg38 once for all records, check ref match & whole-147bp mask, return per-arm structures."""
    n = len(records)
    by_c19: dict[str, list[int]] = defaultdict(list)
    for i, rec in enumerate(records):
        if not ctx.guard.allow_chrom(rec[0]):  # VERY FIRST GUARD
            continue
        by_c19[rec[0]].append(i)

    lifted_c = [""] * n
    lifted_p = np.full(n, -1, dtype=np.int64)
    n_lo_ok = n_ref_ok = n_mask_ok = 0
    idx_to_c = ctx.fast_lo.chrom_list

    for c19, idxs in by_c19.items():
        pos_arr = np.array([records[i][1] for i in idxs], dtype=np.int64)
        ok_lo, q_ci, q_pos = ctx.fast_lo.lift_batch(c19, pos_arr)
        for j, i_orig in enumerate(idxs):
            if not ok_lo[j]:
                continue
            c38 = idx_to_c[int(q_ci[j])]
            if not ctx.guard.allow_chrom(c38):  # STRICT GUARD
                continue
            n_lo_ok += 1
            p38 = int(q_pos[j])
            s38 = ctx.hg38_seqs[c38]
            if p38 < 160 or p38 >= len(s38) - 160:
                continue
            if s38[p38] != records[i_orig][3]:
                continue
            n_ref_ok += 1
            if not ctx.win_ok[c38][p38]:
                continue
            n_mask_ok += 1
            lifted_c[i_orig] = c38
            lifted_p[i_orig] = p38

    valid_idx_raw = np.flatnonzero(lifted_p >= 0)
    # Cross-donor exact-locus recurrence check
    locus_donors: dict[tuple[str, int], set[str]] = defaultdict(set)
    for i in valid_idx_raw:
        locus_donors[(lifted_c[int(i)], int(lifted_p[int(i)]))].add(records[int(i)][2])
    rec_loci = {k for k, v in locus_donors.items() if len(v) >= 2}
    valid_idx = np.array([int(i) for i in valid_idx_raw if (lifted_c[int(i)], int(lifted_p[int(i)])) not in rec_loci], dtype=np.int64)
    n_rec_events = int(valid_idx_raw.size - valid_idx.size)
    # Also compute pooled kataegis-free thinning mask across ALL APOBEC SNVs
    vc_list = [lifted_c[i] for i in valid_idx]
    vp_arr = lifted_p[valid_idx]
    vd_list = [records[i][2] for i in valid_idx]
    keep_pooled = thin_events_per_donor(vc_list, vp_arr, vd_list, min_dist=200, seed=seed + 999)
    pooled_set = set(int(valid_idx[k]) for k in np.flatnonzero(keep_pooled))

    arm_names = ("SBS13_CG", "SBS13_CA", "SBS2_CT")
    arms_out: dict[str, dict] = {}
    for ai, aname in enumerate(arm_names):
        sel = [int(i) for i in valid_idx if records[i][4] == aname]
        c_sub = [lifted_c[i] for i in sel]
        p_sub = lifted_p[sel]
        d_sub = [records[i][2] for i in sel]
        keep_arm = thin_events_per_donor(c_sub, p_sub, d_sub, min_dist=200, seed=seed + ai)

        def _pack(indices: list[int]) -> tuple[dict[str, np.ndarray], dict[str, list[str]], dict[str, list[str]]]:
            pc_l: dict[str, list[int]] = defaultdict(list)
            dc_l: dict[str, list[str]] = defaultdict(list)
            tc_l: dict[str, list[str]] = defaultdict(list)
            for idx_r in indices:
                c38 = lifted_c[idx_r]
                pc_l[c38].append(int(lifted_p[idx_r]))
                dc_l[c38].append(records[idx_r][2])
                tc_l[c38].append(records[idx_r][5])
            pc_out, dc_out, tc_out = {}, {}, {}
            for c38, pl in pc_l.items():
                ap = np.array(pl, dtype=np.int64)
                oi = np.argsort(ap)
                pc_out[c38] = ap[oi]
                dc_out[c38] = [dc_l[c38][int(j)] for j in oi]
                tc_out[c38] = [tc_l[c38][int(j)] for j in oi]
            return pc_out, dc_out, tc_out

        arm_idx_thinned = [sel[int(k)] for k in np.flatnonzero(keep_arm)]
        pooled_idx_thinned = [i for i in arm_idx_thinned if i in pooled_set]
        ytca_idx = [i for i in arm_idx_thinned if records[i][6] == "YTCA"]
        rtca_idx = [i for i in arm_idx_thinned if records[i][6] == "RTCA"]
        lag_idx = [i for i in arm_idx_thinned if np.isfinite(rfd_vals[i]) and rfd_vals[i] >= 0.25]
        lead_idx = [i for i in arm_idx_thinned if np.isfinite(rfd_vals[i]) and rfd_vals[i] <= -0.25]

        p_arm, d_arm, t_arm = _pack(arm_idx_thinned)
        p_pool, d_pool, _ = _pack(pooled_idx_thinned)
        p_ytca, d_ytca, _ = _pack(ytca_idx)
        p_rtca, d_rtca, _ = _pack(rtca_idx)
        p_lag, d_lag, _ = _pack(lag_idx)
        p_lead, d_lead, _ = _pack(lead_idx)

        pwr = summarize_power_and_donors([records[i][2] for i in arm_idx_thinned])
        arms_out[aname] = {
            "primary": (p_arm, d_arm, t_arm),
            "pooled_thinned": (p_pool, d_pool),
            "YTCA": (p_ytca, d_ytca),
            "RTCA": (p_rtca, d_rtca),
            "RFD_lagging": (p_lag, d_lag),
            "RFD_leading": (p_lead, d_lead),
            "qc": {
                "n_hg19_raw": sum(1 for r in records if r[4] == aname),
                "n_hg38_masked": len(sel),
                "n_thinned_per_arm": len(arm_idx_thinned),
                "n_thinned_pooled_kataegis_free": len(pooled_idx_thinned),
                "n_YTCA": len(ytca_idx),
                "n_RTCA": len(rtca_idx),
                "n_RFD_lagging": len(lag_idx),
                "n_RFD_leading": len(lead_idx),
                **pwr,
            },
        }

    global_qc = {
        "n_hg19_total": n,
        "n_hg38_liftover_ok": n_lo_ok,
        "n_hg38_refmatch": n_ref_ok,
        "refmatch_frac": round(n_ref_ok / max(n_lo_ok, 1), 4),
        "n_hg38_whole147_masked": n_mask_ok,
        "n_recurrent_loci_removed": len(rec_loci),
        "n_events_removed_recurrent": n_rec_events,
    }
    return arms_out, global_qc


def _compute_tcn_reweights(
    target_tris: dict[str, list[str]],
    ref_tris: dict[str, list[str]],
) -> dict[str, np.ndarray]:
    """Compute per-event weights matching `target_tris` TCN composition to `ref_tris`."""
    ref_cnt = Counter(t for lst in ref_tris.values() for t in lst)
    tgt_cnt = Counter(t for lst in target_tris.values() for t in lst)
    ref_tot = max(sum(ref_cnt.values()), 1)
    tgt_tot = max(sum(tgt_cnt.values()), 1)
    ratios = {t: (ref_cnt[t] / ref_tot) / max(tgt_cnt[t] / tgt_tot, 1e-9) for t in TCN_TRIS}
    out = {}
    for c, lst in target_tris.items():
        out[c] = np.array([ratios.get(t, 1.0) for t in lst], dtype=np.float64)
    return out


def main() -> None:
    t_start = time.time()
    guard = load_split_guard(("DEV",), verify_sha256=True)
    records, guard_counts = _extract_dev_apobec_snvs(guard)
    print(f"[armB] Extracted {len(records):,} DEV APOBEC SNVs; annotating hg19 HeLa_S3 RFD...", flush=True)
    rfd_vals = _annotate_hela_rfd(
        [r[0] for r in records],
        np.array([r[1] for r in records], dtype=np.int64),
        np.array([r[7] for r in records], dtype=np.bool_),
    )
    n_lag = int(np.sum(np.isfinite(rfd_vals) & (rfd_vals >= 0.25)))
    n_lead = int(np.sum(np.isfinite(rfd_vals) & (rfd_vals <= -0.25)))
    print(f"[armB] RFD calibration: lagging={n_lag:,} vs leading={n_lead:,} (ratio={n_lag/max(n_lead,1):.2f}x)", flush=True)

    ctx = load_dev_chromatin_context(guard, mask_radii=(6, 10))
    arms_data, global_qc = _lift_filter_subset(ctx, records, rfd_vals)
    for aname, ad in arms_data.items():
        qc = ad["qc"]
        print(
            f"   {aname:10s}: hg19={qc['n_hg19_raw']:7,d} | thinned={qc['n_thinned_per_arm']:6,d} | "
            f"pooled_thin={qc['n_thinned_pooled_kataegis_free']:6,d} | donors={qc['n_donors']:3d} (eff={qc['kish_N_donors_eff']:5.1f})",
            flush=True,
        )

    # Collect A2 data for primary, pooled-thinned, TCN-reweighted, and strata
    a2_primary = {}
    a2_single = {}
    a2_curves = {}
    ref_tris = arms_data["SBS13_CG"]["primary"][2]
    for aname in ("SBS13_CG", "SBS13_CA", "SBS2_CT"):
        p_c, d_c, _ = arms_data[aname]["primary"]
        arm_d = collect_a2_arm_data(ctx, aname, p_c, d_c)
        a2_primary[aname] = arm_d
        a2_single[aname] = summarize_a2_single_arm(ctx, arm_d, run_shift_null=True, seed=6200 + len(a2_single) * 20)
        a2_curves[aname] = {
            "r_rot_4mer": [round(float(x), 5) for x in arm_d.r_rot_4mer],
            "r_rot_7mer": [round(float(x), 5) for x in arm_d.r_rot_7mer],
            "r_trans_4mer": [round(float(x), 5) for x in arm_d.r_trans_4mer],
        }

    # Within-tumor paired donor-cluster contrasts
    pairs = [
        ("SBS13_CG_vs_SBS2_CT", "SBS13_CG", "SBS2_CT"),
        ("SBS13_CG_vs_SBS13_CA", "SBS13_CG", "SBS13_CA"),
        ("SBS13_CA_vs_SBS2_CT", "SBS13_CA", "SBS2_CT"),
    ]
    a2_contrasts = {}
    a1_contrasts = {}
    for pname, kx, ky in pairs:
        print(f"[armB] Evaluating within-tumor paired contrast: {pname}...", flush=True)
        a2_contrasts[pname] = {
            "7mer": compare_a2_donor_swap(a2_primary[kx], a2_primary[ky], use_7mer=True, n_perm=1000, seed=7200 + len(a2_contrasts) * 20, paired_only=True),
            "4mer": compare_a2_donor_swap(a2_primary[kx], a2_primary[ky], use_7mer=False, n_perm=1000, seed=7700 + len(a2_contrasts) * 20, paired_only=True),
        }
        px, dx, _ = arms_data[kx]["primary"]
        py, dy, _ = arms_data[ky]["primary"]
        a1_contrasts[pname] = evaluate_a1_arm_pair(ctx, px, dx, py, dy, mask_radii=(6, 10), seed=5500 + len(a1_contrasts) * 50, paired_only=True)

    # Sensitivity checks: TCN-reweighted matching, pooled kataegis-free thinning, YTCA/RTCA, RFD lagging/leading
    sens: dict = {}
    # 1. TCN-reweighted SBS13_CG vs SBS2_CT & SBS13_CA
    a2_rew = {"SBS13_CG": a2_primary["SBS13_CG"]}
    for aname in ("SBS13_CA", "SBS2_CT"):
        p_c, d_c, t_c = arms_data[aname]["primary"]
        w_c = _compute_tcn_reweights(t_c, ref_tris)
        a2_rew[aname] = collect_a2_arm_data(ctx, f"{aname}_tcn_matched", p_c, d_c, event_weights_by_c=w_c)
    sens["tcn_reweighted"] = {
        pname: compare_a2_donor_swap(a2_rew[kx], a2_rew[ky], use_7mer=True, n_perm=1000, seed=8100 + i, paired_only=True)
        for i, (pname, kx, ky) in enumerate(pairs)
    }
    # 2. Pooled kataegis-free thinning + YTCA + RTCA + RFD_lagging + RFD_leading
    for stratum in ("pooled_thinned", "YTCA", "RTCA", "RFD_lagging", "RFD_leading"):
        a2_st = {
            aname: collect_a2_arm_data(ctx, f"{aname}_{stratum}", *arms_data[aname][stratum])
            for aname in ("SBS13_CG", "SBS13_CA", "SBS2_CT")
        }
        sens[stratum] = {
            pname: compare_a2_donor_swap(a2_st[kx], a2_st[ky], use_7mer=True, n_perm=1000, seed=8200 + len(sens) * 10 + i, paired_only=True)
            for i, (pname, kx, ky) in enumerate(pairs)
        }

    oracles = run_oracle_fail_checks(ctx, seed=9951)

    kept_chroms = set(ctx.hg38_seqs.keys())
    for ad in arms_data.values():
        kept_chroms.update(ad["primary"][0].keys())
    val_dev_kept = sum(1 for c in kept_chroms if guard.chrom_to_split.get(c) == "VAL_DEV")
    vault_final_kept = sum(1 for c in kept_chroms if guard.chrom_to_split.get(c) == "VAULT_FINAL")
    if val_dev_kept != 0 or vault_final_kept != 0:
        raise RuntimeError(f"Vault leak detected: val_dev={val_dev_kept}, vault_final={vault_final_kept}")

    out = {
        "gate": "Gate_0_Arm_B",
        "split": "DEV_ONLY",
        "wall_time_sec": round(time.time() - t_start, 2),
        "guard_telemetry": {
            "val_dev_chroms_seen": val_dev_kept,
            "vault_final_chroms_seen": vault_final_kept,
            **guard_counts,
        },
        "rfd_calibration": {
            "n_lagging_ge_0p25": n_lag,
            "n_leading_le_m0p25": n_lead,
            "lag_to_lead_ratio": round(n_lag / max(n_lead, 1), 3),
        },
        "global_qc": global_qc,
        "dyad_stats": {
            **ctx.dyad_stats,
            "dyad_ww_phi_deg": ctx.dyad_ww_phi_deg,
            "mouse_template_M6_fisher_gain": round(ctx.mouse_templates[6]["fisher_gain_12_vs_ww"], 3),
            "mouse_template_M10_fisher_gain": round(ctx.mouse_templates[10]["fisher_gain_12_vs_ww"], 3),
        },
        "axes": {
            "d_rot_147": T_BASE_147.astype(int).tolist(),
            "d_trans_301": T_TRANS_301.astype(int).tolist(),
            "all_freqs_63": [round(float(f), 8) for f in ALL_FREQS],
            "n_on": int(N_ON),
            "dyad_ww_profile_146": [round(float(x), 6) for x in ctx.dyad_ww_profile],
        },
        "qc_and_power": {k: v["qc"] for k, v in arms_data.items()},
        "a2_single_arms": a2_single,
        "a2_contrasts": a2_contrasts,
        "a1_contrasts": a1_contrasts,
        "sensitivities": sens,
        "a2_curves": a2_curves,
        "oracle_fail_checks": oracles,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"[armB] Wrote {OUT_JSON} in {out['wall_time_sec']}s")


if __name__ == "__main__":
    main()
