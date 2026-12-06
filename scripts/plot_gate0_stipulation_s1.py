"""Generate mandatory Stipulation-S1 phasing & translational plots for Gate 0 (Arm A & Arm B).

Reads ONLY committed JSON outputs (results/gate0_armA_summary.json and results/gate0_armB_summary.json)
with zero hard-coded numeric results.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
RES_DIR = REPO_ROOT / "results"
ARMA_JSON = RES_DIR / "gate0_armA_summary.json"
ARMB_JSON = RES_DIR / "gate0_armB_summary.json"


def _smooth(y: np.ndarray, k: int = 5) -> np.ndarray:
    if k <= 1 or y.size < k:
        return y
    ker = np.ones(k, dtype=np.float64) / k
    return np.convolve(np.pad(y, (k // 2, k // 2), mode="edge"), ker, mode="valid")


def _plot_broken_spectrum(ax: plt.Axes, periods: np.ndarray, y: np.ndarray, on_lo: float, on_hi: float, col: str, label: str) -> None:
    """Plot ON-band and left/right sidebands as separate line segments without bridging frequency gaps."""
    segs = [
        periods < on_lo - 0.01,
        (periods >= on_lo - 0.01) & (periods <= on_hi + 0.01),
        periods > on_hi + 0.01,
    ]
    for si, mask in enumerate(segs):
        p_s, y_s = periods[mask], y[mask]
        ord_s = np.argsort(p_s)
        ax.plot(p_s[ord_s], y_s[ord_s], color=col, lw=1.4, label=(label if si == 1 else None))


def _add_dyad_reference(ax: plt.Axes, ww_prof: np.ndarray, y_anchor: float = 0.85, scale: float = 1.6) -> None:
    """Overlay GSE296340 (-1 bp) physical dyad WW-SS reference curve (Stipulation S1)."""
    t_ww = np.arange(-72.5, 73.0, 1.0, dtype=np.float64)
    ww_c = ww_prof - np.mean(ww_prof)
    ax.plot(
        t_ww,
        y_anchor + scale * ww_c,
        color="#2ca02c",
        lw=1.3,
        ls="--",
        alpha=0.80,
        label="GSE296340 (-1 bp) dyad WW-SS ref (shifted)",
    )


def _shade_trans_zones(ax: plt.Axes) -> None:
    ax.axvspan(-50, 50, color="#1f77b4", alpha=0.07, label="Core inner (|d|<=50)")
    ax.axvspan(-39, -34, color="#ff7f0e", alpha=0.14)
    ax.axvspan(34, 39, color="#ff7f0e", alpha=0.14, label="SHL +-3.5 (34..39)")
    ax.axvspan(-120, -80, color="#7f7f7f", alpha=0.10)
    ax.axvspan(80, 120, color="#7f7f7f", alpha=0.10, label="Linker (80..120)")
    ax.axhline(1.0, color="#444444", lw=0.8, ls=":")


def plot_arm_a(data: dict) -> Path:
    fig, axes = plt.subplots(2, 2, figsize=(15.5, 10.5))
    ax_a, ax_b = axes[0, 0], axes[0, 1]
    ax_c, ax_d = axes[1, 0], axes[1, 1]

    d_rot = np.array(data["axes"]["d_rot_147"], dtype=np.float64)
    d_tr = np.array(data["axes"]["d_trans_301"], dtype=np.float64)
    freqs = np.array(data["axes"]["all_freqs_63"], dtype=np.float64)
    n_on = int(data["axes"]["n_on"])
    ww_prof = np.array(data["axes"]["dyad_ww_profile_146"], dtype=np.float64)

    # Panel A: PCAWG TMEJ vs c-NHEJ rotational A2 (7-mer) vs GSE296340 dyad ref
    curves = data["a2_curves"]
    sing = data["a2_single_arms"]
    cont_a2 = data["a2_contrasts"]

    for key, col, lbl in [
        ("pcawg__TMEJ_mid", "#d62728", "PCAWG TMEJ (MH-mid)"),
        ("pcawg__cNHEJ_mid", "#1f77b4", "PCAWG c-NHEJ (MH-mid)"),
    ]:
        if key in curves and key in sing:
            r7 = np.array(curves[key]["r_rot_7mer"], dtype=np.float64)
            s = sing[key]
            r7m = s.get("rot_7mer", {})
            ax_a.plot(
                d_rot,
                r7,
                color=col,
                lw=1.4,
                alpha=0.92,
                label=(
                    f"{lbl}: N={s.get('n_in_rot', 0):,}, "
                    f"phi={r7m.get('phi_rate_deg', 'NA')} deg, "
                    f"amp={r7m.get('approx_rel_rate_amp_f0', 'NA')}, R_nb={r7m.get('R_nb', 'NA')}"
                ),
            )
    _add_dyad_reference(ax_a, ww_prof, y_anchor=0.80, scale=1.5)
    c_pc = cont_a2.get("pcawg_TMEJ_vs_cNHEJ_mid", {}).get("7mer", {})
    ax_a.axhline(1.0, color="#444444", lw=0.8, ls=":")
    ax_a.set_title(
        f"Arm A1: PCAWG TMEJ vs c-NHEJ A2 Rotational (7-mer)\n"
        f"Paired donor swap: |dZ|={c_pc.get('abs_delta_Z_norm_f0', 'NA')}, "
        f"p_f0={c_pc.get('p_f0_donor_swap_1000', 'NA')}, p_FWER={c_pc.get('p_FWER_donor_swap_1000', 'NA')} "
        f"(D={c_pc.get('n_donors_rot_contrast', 0)})",
        fontsize=10.5,
    )
    ax_a.set_xlabel("Distance from GSE296340 (-1 bp) dyad (bp)")
    ax_a.set_ylabel("O/E (7-mer conditioned)")
    ax_a.legend(loc="upper right", fontsize=8.0, framealpha=0.88)

    # Panel B: Translational [-150..+150] (PCAWG TMEJ/c-NHEJ + PCAWG SV MH2-10/MH0)
    for key, col, ls, lbl in [
        ("pcawg__TMEJ_mid", "#d62728", "-", "PCAWG TMEJ"),
        ("pcawg__cNHEJ_mid", "#1f77b4", "-", "PCAWG c-NHEJ"),
        ("sv__SV_MH2_10", "#ff7f0e", "--", "PCAWG SV MH 2-10"),
        ("sv__SV_MH0", "#9467bd", "--", "PCAWG SV MH 0"),
    ]:
        if key in curves and key in sing:
            rt = _smooth(np.array(curves[key]["r_trans_4mer"], dtype=np.float64), k=5)
            tr_m = sing[key].get("translational", {})
            ax_b.plot(
                d_tr,
                rt,
                color=col,
                ls=ls,
                lw=1.4,
                label=f"{lbl} (log2 C/L={tr_m.get('log2_core_vs_linker', 'NA')}, N={tr_m.get('n_in_trans', 0):,})",
            )
    _shade_trans_zones(ax_b)
    tr_c_pc = c_pc.get("translational_contrast", {})
    tr_c_sv = cont_a2.get("sv_MH2_10_vs_MH0", {}).get("7mer", {}).get("translational_contrast", {})
    ax_b.set_title(
        f"Arm A2: Translational Core vs Linker ([-150..+150], 5-bp smooth)\n"
        f"PCAWG dLog2(C/L)={tr_c_pc.get('delta_log2_core_linker_x_minus_y', 'NA')} (p={tr_c_pc.get('p_core_linker_donor_swap_1000', 'NA')}); "
        f"SV dLog2(C/L)={tr_c_sv.get('delta_log2_core_linker_x_minus_y', 'NA')} (p={tr_c_sv.get('p_core_linker_donor_swap_1000', 'NA')})",
        fontsize=10.0,
    )
    ax_b.set_xlabel("Signed offset to nearest GSE296340 (-1 bp) dyad (bp)")
    ax_b.set_ylabel("O/E (4-mer nearest-dyad conditioned)")
    ax_b.legend(loc="upper right", fontsize=7.8, framealpha=0.88)

    # Panel C: HMF AmpliconRepository ecDNA vs BFB vs Linear (A2 7-mer rotational)
    for key, col, lbl in [
        ("hmf__ecDNA", "#e377c2", "HMF ecDNA"),
        ("hmf__BFB", "#8c564b", "HMF BFB"),
        ("hmf__Linear", "#17becf", "HMF Linear"),
    ]:
        if key in curves and key in sing:
            r7 = np.array(curves[key]["r_rot_7mer"], dtype=np.float64)
            s = sing[key]
            r7m = s.get("rot_7mer", {})
            ax_c.plot(
                d_rot,
                r7,
                color=col,
                lw=1.35,
                alpha=0.90,
                label=(
                    f"{lbl}: N={s.get('n_in_rot', 0):,}, "
                    f"phi={r7m.get('phi_rate_deg', 'NA')} deg, "
                    f"amp={r7m.get('approx_rel_rate_amp_f0', 'NA')}"
                ),
            )
    _add_dyad_reference(ax_c, ww_prof, y_anchor=0.78, scale=1.5)
    c_hmf = cont_a2.get("hmf_ecDNA_vs_NonEcDNA_Amplicon", {}).get("7mer", {})
    tr_hmf = c_hmf.get("translational_contrast", {})
    ax_c.axhline(1.0, color="#444444", lw=0.8, ls=":")
    ax_c.set_title(
        f"Arm A3: HMF Amplicon ecDNA vs BFB / Linear (A2 7-mer)\n"
        f"ecDNA vs Non-ecDNA swap: p_f0={c_hmf.get('p_f0_donor_swap_1000', 'NA')}, "
        f"dLog2(C/L)={tr_hmf.get('delta_log2_core_linker_x_minus_y', 'NA')} (p={tr_hmf.get('p_core_linker_donor_swap_1000', 'NA')})",
        fontsize=10.0,
    )
    ax_c.set_xlabel("Distance from GSE296340 (-1 bp) dyad (bp)")
    ax_c.set_ylabel("O/E (7-mer conditioned)")
    ax_c.legend(loc="upper right", fontsize=8.0, framealpha=0.88)

    # Panel D: A1 M=12 masked rank-12 spectra (ON-band vs sideband)
    periods = 1.0 / freqs
    on_lo, on_hi = float(periods[:n_on].min()), float(periods[:n_on].max())
    ax_d.axvspan(on_lo, on_hi, color="#2ca02c", alpha=0.14, label=f"ON-band ({on_lo:.1f}-{on_hi:.1f} bp)")

    a1c = data["a1_contrasts"]
    for cname, col, lbl in [
        ("pcawg_TMEJ_vs_cNHEJ_mid", "#d62728", "PCAWG TMEJ vs c-NHEJ (M=12)"),
        ("hmf_ecDNA_vs_NonEcDNA_Amplicon", "#e377c2", "HMF ecDNA vs Non-ecDNA (M=12)"),
        ("sv_MH2_10_vs_MH0", "#ff7f0e", "PCAWG SV MH2-10 vs MH0 (M=12)"),
    ]:
        sub = a1c.get(cname, {}).get("M12", {}).get("contrast_rank12", {})
        spec = sub.get("s1_diff_spectrum_63")
        if spec:
            sp_arr = np.array(spec, dtype=np.float64)
            sp_norm = sp_arr / max(float(np.median(sp_arr[n_on:])), 1e-18)
            _plot_broken_spectrum(
                ax_d,
                periods,
                sp_norm,
                on_lo,
                on_hi,
                col,
                f"{lbl}: R_nb={sub.get('R_nb_diff_curve', 'NA')}, p_f0={sub.get('p_f0_donor_swap_1000', 'NA')}",
            )
    ax_d.set_title("Arm A4: A1 Map-Free Masked Rank-12 (M=12 bp) Contrast Spectra\n(Normalized to median sideband power)", fontsize=10.5)
    ax_d.set_xlabel("Period (bp)")
    ax_d.set_ylabel("Normalized S1 difference power")
    ax_d.legend(loc="upper right", fontsize=8.0, framealpha=0.88)

    fig.suptitle("chromatin-repair Gate 0 — Arm A Stipulation-S1 Chromatin Overlay (DEV Only)", fontsize=13.0, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    out_path = RES_DIR / "fig_gate0_armA_stipulation_s1.png"
    fig.savefig(out_path, dpi=180)
    plt.close(fig)
    return out_path


def plot_arm_b(data: dict) -> Path:
    fig, axes = plt.subplots(2, 2, figsize=(15.5, 10.5))
    ax_a, ax_b = axes[0, 0], axes[0, 1]
    ax_c, ax_d = axes[1, 0], axes[1, 1]

    d_rot = np.array(data["axes"]["d_rot_147"], dtype=np.float64)
    d_tr = np.array(data["axes"]["d_trans_301"], dtype=np.float64)
    freqs = np.array(data["axes"]["all_freqs_63"], dtype=np.float64)
    n_on = int(data["axes"]["n_on"])
    ww_prof = np.array(data["axes"]["dyad_ww_profile_146"], dtype=np.float64)

    curves = data["a2_curves"]
    sing = data["a2_single_arms"]
    cont_a2 = data["a2_contrasts"]

    # Panel A: SBS13 C>G vs SBS13 C>A vs SBS2 C>T rotational A2 (7-mer) vs GSE296340 dyads
    for key, col, lbl in [
        ("SBS13_CG", "#d62728", "SBS13 C>G (REV1)"),
        ("SBS13_CA", "#ff7f0e", "SBS13 C>A"),
        ("SBS2_CT", "#1f77b4", "SBS2 C>T"),
    ]:
        if key in curves and key in sing:
            r7 = np.array(curves[key]["r_rot_7mer"], dtype=np.float64)
            s = sing[key]
            r7m = s.get("rot_7mer", {})
            ax_a.plot(
                d_rot,
                r7,
                color=col,
                lw=1.35,
                alpha=0.92,
                label=(
                    f"{lbl}: N={s.get('n_in_rot', 0):,}, "
                    f"phi={r7m.get('phi_rate_deg', 'NA')} deg, "
                    f"amp={r7m.get('approx_rel_rate_amp_f0', 'NA')}, R_nb={r7m.get('R_nb', 'NA')}"
                ),
            )
    _add_dyad_reference(ax_a, ww_prof, y_anchor=0.82, scale=1.5)
    ax_a.axhline(1.0, color="#444444", lw=0.8, ls=":")
    ax_a.set_title("Arm B1: APOBEC SBS13 C>G vs C>A vs SBS2 C>T (A2 7-mer)\nOverlaid on GSE296340 (-1 bp) nucleosome dyads", fontsize=10.5)
    ax_a.set_xlabel("Distance from GSE296340 (-1 bp) dyad (bp)")
    ax_a.set_ylabel("O/E (7-mer conditioned)")
    ax_a.legend(loc="upper right", fontsize=8.0, framealpha=0.88)

    # Panel B: Paired rotational difference curves
    r_cg = np.array(curves["SBS13_CG"]["r_rot_7mer"], dtype=np.float64)
    r_ca = np.array(curves["SBS13_CA"]["r_rot_7mer"], dtype=np.float64)
    r_ct = np.array(curves["SBS2_CT"]["r_rot_7mer"], dtype=np.float64)
    c_cg_ct = cont_a2.get("SBS13_CG_vs_SBS2_CT", {}).get("7mer", {})
    c_cg_ca = cont_a2.get("SBS13_CG_vs_SBS13_CA", {}).get("7mer", {})
    ax_b.plot(
        d_rot,
        r_cg - r_ct,
        color="#d62728",
        lw=1.4,
        label=(
            f"SBS13 C>G - SBS2 C>T: |dZ|={c_cg_ct.get('abs_delta_Z_norm_f0', 'NA')}, "
            f"p_f0={c_cg_ct.get('p_f0_donor_swap_1000', 'NA')}, p_FWER={c_cg_ct.get('p_FWER_donor_swap_1000', 'NA')}"
        ),
    )
    ax_b.plot(
        d_rot,
        r_cg - r_ca,
        color="#9467bd",
        lw=1.3,
        alpha=0.88,
        label=(
            f"SBS13 C>G - SBS13 C>A: |dZ|={c_cg_ca.get('abs_delta_Z_norm_f0', 'NA')}, "
            f"p_f0={c_cg_ca.get('p_f0_donor_swap_1000', 'NA')}, p_FWER={c_cg_ca.get('p_FWER_donor_swap_1000', 'NA')}"
        ),
    )
    ax_b.axhline(0.0, color="#444444", lw=0.8, ls=":")
    ax_b.set_title(
        f"Arm B2: Within-Tumor Paired Rotational Contrasts (7-mer)\n"
        f"D(C>G vs C>T)={c_cg_ct.get('n_donors_rot_contrast', 0)} (eff={c_cg_ct.get('kish_N_donors_eff', 'NA')})",
        fontsize=10.5,
    )
    ax_b.set_xlabel("Distance from GSE296340 (-1 bp) dyad (bp)")
    ax_b.set_ylabel("Delta O/E (7-mer conditioned)")
    ax_b.legend(loc="upper right", fontsize=8.0, framealpha=0.88)

    # Panel C: Translational [-150..+150] core vs linker
    for key, col, lbl in [
        ("SBS13_CG", "#d62728", "SBS13 C>G"),
        ("SBS13_CA", "#ff7f0e", "SBS13 C>A"),
        ("SBS2_CT", "#1f77b4", "SBS2 C>T"),
    ]:
        rt = _smooth(np.array(curves[key]["r_trans_4mer"], dtype=np.float64), k=5)
        tr_m = sing[key].get("translational", {})
        ax_c.plot(
            d_tr,
            rt,
            color=col,
            lw=1.4,
            label=f"{lbl} (log2 C/L={tr_m.get('log2_core_vs_linker', 'NA')}, SHL3.5={tr_m.get('shl35_OE', 'NA')})",
        )
    _shade_trans_zones(ax_c)
    tr_cg_ct = c_cg_ct.get("translational_contrast", {})
    ax_c.set_title(
        f"Arm B3: Translational Core vs Linker ([-150..+150], 5-bp smooth)\n"
        f"C>G vs C>T dLog2(C/L)={tr_cg_ct.get('delta_log2_core_linker_x_minus_y', 'NA')} "
        f"(p={tr_cg_ct.get('p_core_linker_donor_swap_1000', 'NA')})",
        fontsize=10.5,
    )
    ax_c.set_xlabel("Signed offset to nearest GSE296340 (-1 bp) dyad (bp)")
    ax_c.set_ylabel("O/E (4-mer nearest-dyad conditioned)")
    ax_c.legend(loc="upper right", fontsize=8.0, framealpha=0.88)

    # Panel D: A1 M=10 masked rank-12 spectra + sensitivity summary
    periods = 1.0 / freqs
    on_lo, on_hi = float(periods[:n_on].min()), float(periods[:n_on].max())
    ax_d.axvspan(on_lo, on_hi, color="#2ca02c", alpha=0.14, label=f"ON-band ({on_lo:.1f}-{on_hi:.1f} bp)")

    a1c = data["a1_contrasts"]
    for pname, col, lbl in [
        ("SBS13_CG_vs_SBS2_CT", "#d62728", "C>G vs C>T (M=10)"),
        ("SBS13_CG_vs_SBS13_CA", "#9467bd", "C>G vs C>A (M=10)"),
        ("SBS13_CA_vs_SBS2_CT", "#ff7f0e", "C>A vs C>T (M=10)"),
    ]:
        sub = a1c.get(pname, {}).get("M10", {}).get("contrast_rank12", {})
        spec = sub.get("s1_diff_spectrum_63")
        if spec:
            sp_arr = np.array(spec, dtype=np.float64)
            sp_norm = sp_arr / max(float(np.median(sp_arr[n_on:])), 1e-18)
            _plot_broken_spectrum(
                ax_d,
                periods,
                sp_norm,
                on_lo,
                on_hi,
                col,
                f"{lbl}: R_nb={sub.get('R_nb_diff_curve', 'NA')}, p_f0={sub.get('p_f0_donor_swap_1000', 'NA')}",
            )

    sens = data.get("sensitivities", {})
    tcn_p = sens.get("tcn_reweighted", {}).get("SBS13_CG_vs_SBS2_CT", {}).get("p_f0_donor_swap_1000", "NA")
    pool_p = sens.get("pooled_thinned", {}).get("SBS13_CG_vs_SBS2_CT", {}).get("p_f0_donor_swap_1000", "NA")
    ytca_p = sens.get("YTCA", {}).get("SBS13_CG_vs_SBS2_CT", {}).get("p_f0_donor_swap_1000", "NA")
    rtca_p = sens.get("RTCA", {}).get("SBS13_CG_vs_SBS2_CT", {}).get("p_f0_donor_swap_1000", "NA")
    lag_p = sens.get("RFD_lagging", {}).get("SBS13_CG_vs_SBS2_CT", {}).get("p_f0_donor_swap_1000", "NA")
    lead_p = sens.get("RFD_leading", {}).get("SBS13_CG_vs_SBS2_CT", {}).get("p_f0_donor_swap_1000", "NA")
    ax_d.text(
        0.02,
        0.96,
        f"A2 (C>G vs C>T) sensitivity p_f0:\n"
        f"  TCN-matched={tcn_p} | Pooled-thin={pool_p}\n"
        f"  YTCA={ytca_p} | RTCA={rtca_p}\n"
        f"  RFD lag={lag_p} | RFD lead={lead_p}",
        transform=ax_d.transAxes,
        va="top",
        fontsize=8.0,
        bbox={"boxstyle": "round,pad=0.3", "facecolor": "white", "alpha": 0.85, "edgecolor": "#cccccc"},
    )
    ax_d.set_title("Arm B4: A1 Map-Free Masked Rank-12 (M=10 bp) Contrast Spectra\n(Masks +2..+8 epistasis zone; normalized to sideband median)", fontsize=10.0)
    ax_d.set_xlabel("Period (bp)")
    ax_d.set_ylabel("Normalized S1 difference power")
    ax_d.legend(loc="upper right", fontsize=8.0, framealpha=0.88)

    fig.suptitle("chromatin-repair Gate 0 — Arm B Stipulation-S1 Chromatin Overlay (DEV Only)", fontsize=13.0, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    out_path = RES_DIR / "fig_gate0_armB_stipulation_s1.png"
    fig.savefig(out_path, dpi=180)
    plt.close(fig)
    return out_path


def main() -> None:
    if ARMA_JSON.exists():
        p_a = plot_arm_a(json.loads(ARMA_JSON.read_text(encoding="utf-8")))
        print(f"Wrote {p_a}")
    if ARMB_JSON.exists():
        p_b = plot_arm_b(json.loads(ARMB_JSON.read_text(encoding="utf-8")))
        print(f"Wrote {p_b}")


if __name__ == "__main__":
    main()
