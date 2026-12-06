"""Gate 0 Arm A — Chromatin Geometry of TMEJ/Pol-theta vs c-NHEJ & Cancer ecDNA Closure (DEV Only).

Enforces ChromatinRepairSplitGuard(("DEV",)) as the VERY FIRST statement in every parser loop.
Zero new downloads: reuses frozen juncmech v0.5.4 (eccdna_investigation) + WEFT-Phase-MC (weft-phase).

Substrates evaluated on strict DEV intersection (weft-phase DEV chroms x eccdna_investigation DEV donors/samples):
  1. PCAWG somatic deletions (DEL >= 5 bp) & insertions (INS >= 3 bp) scored by juncmech v0.5.4
     - TMEJ (P >= 0.80) vs c-NHEJ (P >= 0.80), plus DEL-5..20bp length-matched & MH-midpoint controls
  2. HMF AmpliconRepository exact-bp closure junctions
     - ecDNA vs BFB vs Linear vs Complex-non-cyclic (+ within-amplicon TMEJ vs c-NHEJ & hom_len<=0)
  3. PCAWG Consensus SVs (ICGC + TCGA exact 1-bp BEDPE breakends)
     - SV_MHge2 (m_exact >= 2 bp) vs SV_MH0 (m_exact == 0 bp)

Outputs: results/gate0_armA_summary.json
"""

from __future__ import annotations

import csv
import gc
import gzip
import json
import subprocess
import sys
import tarfile
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
ECC_SRC = Path("/home/oliver/code/eccdna_investigation/src")
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
if str(ECC_SRC) not in sys.path:
    sys.path.insert(0, str(ECC_SRC))

from juncmech.coords import (  # noqa: E402
    amplicon_ins_to_canonical,
    amplicon_to_canonical_cuts,
    exact_deletion_mh,
    flank_kmer_diversity,
    iter_fasta_chroms,
)
from juncmech.gapped_mh import extract_breakend_arms, score_canonical_mh  # noqa: E402
from juncmech.mixture import (  # noqa: E402
    IDX_ARTIFACT,
    IDX_CNHEJ,
    IDX_TMEJ,
    JunctionEvidence,
    fit_sample_mixture,
    score_junction_posteriors_fixed_prior,
)
from juncmech.tins import scan_breakend_tins  # noqa: E402
from juncmech.tracks import (  # noqa: E402
    load_bed_index,
    load_dispersed_rmsk_families,
    load_rmsk_indices,
    lookup_rmsk_families,
)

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
ECC_DATA = Path("/home/oliver/code/eccdna_investigation/data")
ECC_SPLITS = Path("/home/oliver/code/eccdna_investigation/splits")

HG19_FA = SHARED / "pcawg" / "hg19.fa.gz"
HG19_RMSK = SHARED / "annotations" / "hg19_rmsk.txt.gz"
HG19_M50_BED = ECC_DATA / "umap" / "hg19.k50.umap_m50_eq1.bed.gz"
PCAWG_MAF = SHARED / "pcawg" / "final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz"
PCAWG_META_ANN = ECC_DATA / "pcawg_meta" / "icgc_sample_annotations_summary_table.txt"
PCAWG_SV_ICGC = SHARED / "pcawg" / "consensus_sv" / "final_consensus_sv_bedpe_passonly.icgc.public.tgz"
PCAWG_SV_TCGA = SHARED / "pcawg" / "consensus_sv" / "final_consensus_sv_bedpe_passonly.tcga.public.tgz"
HMF_TAR = ECC_DATA / "amplicon" / "hmf_graphs_only.tar.gz"
OUT_JSON = REPO_ROOT / "results" / "gate0_armA_summary.json"


def _mh_midpoint_shift(side: str, p_right: int, q_left: int, is_arm1: bool) -> int:
    """Shift-invariant signed offset to center coordinate on the contiguous MH tract."""
    if is_arm1:
        return ((p_right - q_left) // 2) if side == "L" else ((q_left - p_right) // 2)
    return ((p_right - q_left) // 2) if side == "R" else ((q_left - p_right) // 2)


def _load_preferred_pcawg_aliquots(guard: ChromatinRepairSplitGuard) -> dict[str, str]:
    """Return preferred DEV aliquot_id -> donor_id (matching gate2a_pcawg_deconvolution.py)."""
    ann = pd.read_csv(PCAWG_META_ANN, sep="\t", dtype=str)
    # FIRST FILTER: strict DEV vault guard
    ann = ann[
        ann["icgc_donor_id"].isin(guard.armA_pcawg_donors)
        & ann["tumour_aliquot_id"].isin(guard.armA_pcawg_aliquots)
    ].copy()
    ann["is_pref_num"] = (ann["is_preferred"].str.upper() == "TRUE").astype(int)
    ann = ann.sort_values(["icgc_donor_id", "is_pref_num", "tumour_aliquot_id"], ascending=[True, False, True])
    ann = ann.drop_duplicates(subset=["icgc_donor_id"], keep="first")
    return dict(zip(ann["tumour_aliquot_id"], ann["icgc_donor_id"]))


def _extract_hg19_arm_a_substrates(guard: ChromatinRepairSplitGuard) -> tuple[dict, dict]:
    """Extract and score all 3 Arm A substrates on hg19 DEV chroms & DEV donors/samples."""
    guard_counts = Counter()
    pref_aliquot_to_donor = _load_preferred_pcawg_aliquots(guard)
    pref_aliquots = set(pref_aliquot_to_donor.keys())

    # 1. Stream PCAWG MAF (DEL>=5, INS>=3)
    print("[armA] 1/4 Streaming PCAWG MAF (DEV preferred aliquots, DEV chroms only)...", flush=True)
    maf_by_chrom: dict[str, list[tuple]] = defaultdict(list)
    proc = subprocess.Popen(["gzip", "-dc", str(PCAWG_MAF)], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    assert proc.stdout is not None
    for row in csv.DictReader(proc.stdout, delimiter="\t"):
        donor_id = row["Donor_ID"].strip()
        # FIRST STATEMENT: dual vault exclusion guard
        if not guard.allow_armA_pcawg_donor(donor_id):
            guard_counts["maf_non_dev_donor_skipped"] += 1
            continue
        chrom = normalize_chrom(row["Chromosome"])
        if not guard.allow_chrom(chrom):
            guard_counts["maf_non_dev_chrom_skipped"] += 1
            continue
        aliquot_id = row["Tumor_Sample_Barcode"].strip()
        if aliquot_id not in pref_aliquots:
            continue
        vt = row["Variant_Type"]
        if vt not in ("DEL", "INS"):
            continue
        s1, e1 = int(row["Start_position"]), int(row["End_position"])
        if vt == "DEL":
            s0, e0 = s1 - 1, e1
            if (e0 - s0) < 5:
                continue
            alt_seq = ""
        else:
            alt_seq = row["Tumor_Seq_Allele2"].upper()
            if len(alt_seq) < 3 or any(b not in "ACGT" for b in alt_seq):
                continue
            s0, e0 = s1, s1
        maf_by_chrom[chrom].append((donor_id, vt, s0, e0, alt_seq))
        guard_counts["maf_dev_indels_raw"] += 1
    proc.wait()

    # 2. Stream HMF AmpliconRepository exact-bp junctions
    print("[armA] 2/4 Streaming HMF AmpliconRepository (DEV samples & DEV chroms only)...", flush=True)
    amp_ctx_sets: dict[tuple[str, str], set[str]] = defaultdict(set)
    hmf_records: list[tuple] = []
    with tarfile.open(HMF_TAR, "r:gz") as tf:
        ctx_mem = next((m for m in tf.getmembers() if m.isfile() and m.name.endswith("_ecDNA_context_calls.tsv")), None)
        if ctx_mem is not None:
            fh = tf.extractfile(ctx_mem)
            assert fh is not None
            for raw in fh:
                line = raw.decode("utf-8")
                if "_amplicon" not in line:
                    continue
                sn = line.split("_amplicon", 1)[0]
                if not guard.allow_armA_hmf_sample(sn):  # FIRST GUARD
                    continue
                parts = line.strip().split("\t")
                if len(parts) >= 2:
                    amp_tok = "amplicon" + parts[0].split("_amplicon", 1)[1].split("_ecDNA")[0]
                    amp_ctx_sets[(sn, amp_tok)].add(parts[1])
        amp_ctx = {k: (next(iter(v)) if len(v) == 1 else "Mixed") for k, v in amp_ctx_sets.items()}

        for m in tf.getmembers():
            if not m.isfile() or not m.name.endswith("_SV_summary.tsv"):
                continue
            fname = Path(m.name).name
            sn = fname.split("_amplicon")[0]
            # FIRST STATEMENT: HMF sample guard
            if not guard.allow_armA_hmf_sample(sn):
                guard_counts["hmf_non_dev_files_skipped"] += 1
                continue
            guard_counts["hmf_dev_files"] += 1
            amp_tok = "amplicon" + fname.split("_amplicon")[1].split("_SV_summary")[0]
            fh = tf.extractfile(m)
            assert fh is not None
            for r in csv.DictReader((ln.decode("utf-8") for ln in fh), delimiter="\t"):
                c1, c2 = normalize_chrom(r["chrom1"]), normalize_chrom(r["chrom2"])
                # FIRST ROW GUARD: both breakends must be DEV chromosomes
                if not guard.allow_junction_chroms(c1, c2):
                    guard_counts["hmf_non_dev_chrom_jxn_skipped"] += 1
                    continue
                hl = r["homology_length"]
                if hl in ("None", "", "NA"):
                    guard_counts["hmf_imprecise_skipped"] += 1
                    continue
                hom_len = int(hl)
                p1, f1 = int(r["pos1"]), int(r["pos1_flanking_coordinate"])
                p2, f2 = int(r["pos2"]), int(r["pos2_flanking_coordinate"])
                ori = r["orientation"]
                cut1, s1, cut2, s2 = amplicon_to_canonical_cuts(p1, f1, p2, f2, hom_len)
                raw_ins = r["homology_sequence"].upper() if (hom_len < 0 and r["homology_sequence"] not in ("None", "")) else ""
                ins_seq = amplicon_ins_to_canonical(raw_ins, c1, c2, ori) if raw_ins else ""
                feat = r["features"].strip()
                fcls = feat if feat in ("ecDNA", "BFB", "Complex-non-cyclic", "Linear", "FAN") else ("Multi" if "|" in feat else "Other")
                sv_type = r["sv_type"]
                span = abs(cut2 - cut1) if c1 == c2 else -1
                hmf_records.append((sn, fcls, amp_ctx.get((sn, amp_tok), "NA"), sv_type, span, c1, cut1, s1, c2, cut2, s2, hom_len, ins_seq))
                guard_counts["hmf_dev_exact_jxn"] += 1

    # 3. Stream PCAWG Consensus SVs (ICGC + TCGA BEDPE)
    print("[armA] 3/4 Streaming PCAWG consensus SV BEDPEs (DEV aliquots & DEV chroms only)...", flush=True)
    sv_records: list[tuple] = []
    for tgz_path in (PCAWG_SV_ICGC, PCAWG_SV_TCGA):
        with tarfile.open(tgz_path, "r:gz") as tf:
            for mem in tf.getmembers():
                if not mem.isfile() or not mem.name.endswith(".bedpe.gz"):
                    continue
                ali = Path(mem.name).name.split(".")[0]
                # FIRST STATEMENT: PCAWG Arm A aliquot guard
                if not guard.allow_armA_pcawg_aliquot(ali):
                    guard_counts["sv_non_dev_files_skipped"] += 1
                    continue
                donor_id = guard.armA_pcawg_aliquot_to_donor[ali]
                guard_counts["sv_dev_files"] += 1
                raw = tf.extractfile(mem)
                assert raw is not None
                with gzip.open(raw, "rt") as fh:
                    for r in csv.DictReader(fh, delimiter="\t"):
                        c1, c2 = normalize_chrom(r["chrom1"]), normalize_chrom(r["chrom2"])
                        if not guard.allow_junction_chroms(c1, c2):
                            guard_counts["sv_non_dev_chrom_skipped"] += 1
                            continue
                        st1, en1 = int(r["start1"]), int(r["end1"])
                        st2, en2 = int(r["start2"]), int(r["end2"])
                        if (en1 - st1) != 1 or (en2 - st2) != 1:
                            guard_counts["sv_imprecise_skipped"] += 1
                            continue
                        str1, str2 = r["strand1"].strip(), r["strand2"].strip()
                        if str1 not in ("+", "-") or str2 not in ("+", "-"):
                            continue
                        side1 = "L" if str1 == "+" else "R"
                        side2 = "L" if str2 == "+" else "R"
                        cut1 = en1 if side1 == "L" else st1
                        cut2 = en2 if side2 == "L" else st2
                        sv_records.append((donor_id, r["svclass"], c1, cut1, side1, c2, cut2, side2))
                        guard_counts["sv_dev_exact_jxn"] += 1

    # 4. Load hg19 DEV chroms + Umap M50 + RepeatMasker and score with juncmech v0.5.4
    print("[armA] 4/4 Scoring hg19 substrates with frozen juncmech v0.5.4...", flush=True)
    dev_chroms = set(guard.allowed_chroms)
    m50_idx = load_bed_index(HG19_M50_BED, allowed_chroms=dev_chroms)
    rmsk_all, rmsk_lc = load_rmsk_indices(HG19_RMSK, allowed_chroms=dev_chroms)
    rmsk_fams = load_dispersed_rmsk_families(HG19_RMSK, allowed_chroms=dev_chroms)
    hg19_seqs = {c: seq for c, seq in iter_fasta_chroms(HG19_FA, allowed_chroms=dev_chroms)}

    # Score PCAWG INDELs per donor for exact sample-level mixture posteriors
    pcawg_ev_by_donor: dict[str, list[JunctionEvidence]] = defaultdict(list)
    pcawg_meta_by_donor: dict[str, list[tuple]] = defaultdict(list)
    for chrom, rows in maf_by_chrom.items():
        seq = hg19_seqs[chrom]
        L_c = len(seq)
        for donor_id, vt, s0, e0, alt_seq in rows:
            if s0 < 150 or e0 + 150 >= L_c:
                continue
            if vt == "DEL":
                m50_ok = m50_idx.contains_interval(chrom, s0 - 25, s0) and m50_idx.contains_interval(chrom, e0, e0 + 25)
                in_lc = rmsk_lc.overlaps_interval(chrom, s0 - 10, e0 + 10)
                in_all = rmsk_all.overlaps_interval(chrom, s0 - 10, e0 + 10)
                hom_rep = bool(lookup_rmsk_families(rmsk_fams, chrom, s0) & lookup_rmsk_families(rmsk_fams, chrom, e0))
                brk = extract_breakend_arms(seq, s0, "L", seq, e0, "R", window=100, ins_seq="")
                mh_f = score_canonical_mh(brk, max_scan=80)
                _, _, dlen, is_rep_unit = exact_deletion_mh(seq, s0, e0, max_scan=80)
                fdiv = flank_kmer_diversity(brk.retained_L[-50:], brk.retained_R[:50], k=3)
                ev = JunctionEvidence(
                    m_exact=mh_f.m_exact,
                    ext_1mm_best=mh_f.ext_1mm_best,
                    interrupted_llr_gain_dinuc=mh_f.interrupted_llr_gain_dinuc,
                    ins_len=0,
                    is_tandem_ins=False,
                    tins_neg_log10_p_dinuc=0.0,
                    tins_strand="none",
                    m50_clean=m50_ok,
                    in_rmsk_lc=in_lc,
                    in_rmsk_homologous_pair=hom_rep,
                    flank_3mer_div=fdiv,
                    is_repeat_unit_del=is_rep_unit,
                )
                sh_mid = _mh_midpoint_shift("L", mh_f.p_right, mh_f.q_left, is_arm1=True)
                ref_b_left = seq[s0]
                pcawg_ev_by_donor[donor_id].append(ev)
                pcawg_meta_by_donor[donor_id].append(
                    (chrom, s0, s0 + sh_mid, ref_b_left, seq[s0 + sh_mid], vt, dlen, mh_f.m_exact, m50_ok and (not in_all) and (not is_rep_unit))
                )
            else:
                m50_ok = m50_idx.contains_interval(chrom, s0 - 25, s0 + 25)
                in_lc = rmsk_lc.overlaps_interval(chrom, s0 - 10, s0 + 10)
                in_all = rmsk_all.overlaps_interval(chrom, s0 - 10, s0 + 10)
                brk = extract_breakend_arms(seq, s0, "L", seq, s0, "R", window=100, ins_seq=alt_seq)
                tf = scan_breakend_tins(brk, window=100)
                fdiv = flank_kmer_diversity(brk.retained_L[-50:], brk.retained_R[:50], k=3)
                ev = JunctionEvidence(
                    m_exact=0,
                    ext_1mm_best=0,
                    interrupted_llr_gain_dinuc=0.0,
                    ins_len=len(alt_seq),
                    is_tandem_ins=tf.is_tandem_dup,
                    tins_neg_log10_p_dinuc=tf.neg_log10_p_tins_dinuc,
                    tins_strand=tf.match_strand,
                    m50_clean=m50_ok,
                    in_rmsk_lc=in_lc,
                    in_rmsk_homologous_pair=False,
                    flank_3mer_div=fdiv,
                    is_repeat_unit_del=False,
                )
                pcawg_ev_by_donor[donor_id].append(ev)
                pcawg_meta_by_donor[donor_id].append(
                    (chrom, s0, s0, seq[s0], seq[s0], vt, len(alt_seq), 0, m50_ok and (not in_all))
                )

    pcawg_events: dict[str, list[tuple]] = defaultdict(list)
    for donor_id, evs in pcawg_ev_by_donor.items():
        fit = fit_sample_mixture(evs)
        metas = pcawg_meta_by_donor[donor_id]
        for row_i, (chrom, p_raw, p_mid, ref_raw, ref_mid, vt, dlen, m_ex, clean_ok) in enumerate(metas):
            if not clean_ok:
                continue
            post = fit.posteriors[row_i]
            if float(post[IDX_ARTIFACT]) >= 0.05:
                continue
            if float(post[IDX_TMEJ]) >= 0.80:
                pcawg_events["TMEJ_raw"].append((chrom, p_raw, donor_id, ref_raw))
                pcawg_events["TMEJ_mid"].append((chrom, p_mid, donor_id, ref_mid))
                if vt == "DEL" and 5 <= dlen <= 20:
                    pcawg_events["TMEJ_del5_20_mid"].append((chrom, p_mid, donor_id, ref_mid))
                if m_ex == 0:
                    pcawg_events["TMEJ_mh0_tins_mid"].append((chrom, p_mid, donor_id, ref_mid))
            elif float(post[IDX_CNHEJ]) >= 0.80:
                pcawg_events["cNHEJ_raw"].append((chrom, p_raw, donor_id, ref_raw))
                pcawg_events["cNHEJ_mid"].append((chrom, p_mid, donor_id, ref_mid))
                if vt == "DEL" and 5 <= dlen <= 20:
                    pcawg_events["cNHEJ_del5_20_mid"].append((chrom, p_mid, donor_id, ref_mid))

    # Score HMF AmpliconRepository junctions
    hmf_evs: list[JunctionEvidence] = []
    hmf_meta: list[tuple] = []
    for sn, fcls, ec_ctx, sv_type, span, c1, cut1, s1, c2, cut2, s2, hom_len, ins_seq in hmf_records:
        seq1, seq2 = hg19_seqs.get(c1), hg19_seqs.get(c2)
        if seq1 is None or seq2 is None:
            continue
        if cut1 < 150 or cut1 + 150 >= len(seq1) or cut2 < 150 or cut2 + 150 >= len(seq2):
            continue
        m50_ok = m50_idx.contains_interval(c1, cut1 - 25, cut1 + 25) and m50_idx.contains_interval(c2, cut2 - 25, cut2 + 25)
        in_lc = rmsk_lc.overlaps_interval(c1, cut1 - 10, cut1 + 10) or rmsk_lc.overlaps_interval(c2, cut2 - 10, cut2 + 10)
        in_all = rmsk_all.overlaps_interval(c1, cut1 - 10, cut1 + 10) or rmsk_all.overlaps_interval(c2, cut2 - 10, cut2 + 10)
        hom_rep = bool(lookup_rmsk_families(rmsk_fams, c1, cut1) & lookup_rmsk_families(rmsk_fams, c2, cut2))
        if not (m50_ok and (not in_all)):
            continue
        brk = extract_breakend_arms(seq1, cut1, s1, seq2, cut2, s2, window=100, ins_seq=ins_seq)
        mh_f = score_canonical_mh(brk, max_scan=80)
        tf = scan_breakend_tins(brk, window=100) if ins_seq else None
        fdiv = flank_kmer_diversity(brk.retained_L[-50:], brk.retained_R[:50], k=3)
        is_rep_unit = (sv_type in ("deletion-like", "duplication-like")) and (span > 0) and (mh_f.m_exact >= span) and (ins_seq == "")
        if is_rep_unit:
            continue
        ev = JunctionEvidence(
            m_exact=mh_f.m_exact,
            ext_1mm_best=mh_f.ext_1mm_best,
            interrupted_llr_gain_dinuc=mh_f.interrupted_llr_gain_dinuc,
            ins_len=len(ins_seq),
            is_tandem_ins=(tf.is_tandem_dup if tf else False),
            tins_neg_log10_p_dinuc=(tf.neg_log10_p_tins_dinuc if tf else 0.0),
            tins_strand=(tf.match_strand if tf else "none"),
            m50_clean=m50_ok,
            in_rmsk_lc=in_lc,
            in_rmsk_homologous_pair=hom_rep,
            flank_3mer_div=fdiv,
            is_repeat_unit_del=False,
        )
        sh1 = _mh_midpoint_shift(s1, mh_f.p_right, mh_f.q_left, is_arm1=True)
        sh2 = _mh_midpoint_shift(s2, mh_f.p_right, mh_f.q_left, is_arm1=False)
        hmf_evs.append(ev)
        hmf_meta.append(
            (
                sn,
                fcls,
                hom_len,
                c1,
                cut1 + sh1,
                seq1[cut1 + sh1],
                c2,
                cut2 + sh2,
                seq2[cut2 + sh2],
            )
        )

    hmf_posts = score_junction_posteriors_fixed_prior(hmf_evs)
    hmf_events: dict[str, list[tuple]] = defaultdict(list)
    for idx_h, (sn, fcls, hom_len, c1, p1m, r1m, c2, p2m, r2m) in enumerate(hmf_meta):
        post = hmf_posts[idx_h]
        if float(post[IDX_ARTIFACT]) >= 0.05:
            continue
        pts = [(c1, p1m, sn, r1m), (c2, p2m, sn, r2m)]
        if fcls == "ecDNA":
            hmf_events["ecDNA"].extend(pts)
            if hom_len <= 0:
                hmf_events["ecDNA_blunt_or_ins"].extend(pts)
        elif fcls == "BFB":
            hmf_events["BFB"].extend(pts)
        elif fcls == "Linear":
            hmf_events["Linear"].extend(pts)
        elif fcls == "Complex-non-cyclic":
            hmf_events["Complex"].extend(pts)
        if fcls in ("BFB", "Linear", "Complex-non-cyclic"):
            hmf_events["Non_ecDNA_amplicon"].extend(pts)
        if float(post[IDX_TMEJ]) >= 0.80:
            hmf_events["HMF_TMEJ"].extend(pts)
        elif float(post[IDX_CNHEJ]) >= 0.80:
            hmf_events["HMF_cNHEJ"].extend(pts)

    # Score PCAWG consensus SVs
    sv_events: dict[str, list[tuple]] = defaultdict(list)
    for donor_id, svclass, c1, cut1, side1, c2, cut2, side2 in sv_records:
        seq1, seq2 = hg19_seqs.get(c1), hg19_seqs.get(c2)
        if seq1 is None or seq2 is None:
            continue
        if cut1 < 150 or cut1 + 150 >= len(seq1) or cut2 < 150 or cut2 + 150 >= len(seq2):
            continue
        m50_ok = m50_idx.contains_interval(c1, cut1 - 25, cut1 + 25) and m50_idx.contains_interval(c2, cut2 - 25, cut2 + 25)
        in_all = rmsk_all.overlaps_interval(c1, cut1 - 10, cut1 + 10) or rmsk_all.overlaps_interval(c2, cut2 - 10, cut2 + 10)
        hom_rep = bool(lookup_rmsk_families(rmsk_fams, c1, cut1) & lookup_rmsk_families(rmsk_fams, c2, cut2))
        if not (m50_ok and (not in_all) and (not hom_rep)):
            continue
        brk = extract_breakend_arms(seq1, cut1, side1, seq2, cut2, side2, window=100, ins_seq="")
        mh_f = score_canonical_mh(brk, max_scan=40)
        sh1 = _mh_midpoint_shift(side1, mh_f.p_right, mh_f.q_left, is_arm1=True)
        sh2 = _mh_midpoint_shift(side2, mh_f.p_right, mh_f.q_left, is_arm1=False)
        p1m, p2m = cut1 + sh1, cut2 + sh2
        pts = [(c1, p1m, donor_id, seq1[p1m]), (c2, p2m, donor_id, seq2[p2m])]
        if 2 <= mh_f.m_exact <= 10:
            sv_events["SV_MH2_10"].extend(pts)
        elif mh_f.m_exact == 0:
            sv_events["SV_MH0"].extend(pts)

    del hg19_seqs, m50_idx, rmsk_all, rmsk_lc, rmsk_fams
    gc.collect()

    return (
        {
            "pcawg": dict(pcawg_events),
            "hmf": dict(hmf_events),
            "sv": dict(sv_events),
        },
        dict(guard_counts),
    )


def _lift_mask_thin_arm(
    ctx,
    raw_items: list[tuple[str, int, str, str]],
    seed: int = 42,
) -> tuple[dict[str, np.ndarray], dict[str, list[str]], dict]:
    """Lift hg19 -> hg38, enforce exact ref match + whole-147bp umap/rmsk/TRF mask + 200bp donor thinning."""
    n_hg19 = len(raw_items)
    if n_hg19 == 0:
        return {}, {}, {"n_hg19": 0, "n_hg38_refmatch": 0, "n_hg38_masked": 0, "n_thinned": 0}

    by_c19: dict[str, list[tuple[int, str, str]]] = defaultdict(list)
    for c19, p19, don, ref19 in raw_items:
        if not ctx.guard.allow_chrom(c19):  # VERY FIRST GUARD
            continue
        by_c19[c19].append((p19, don, ref19))

    lifted_c: list[str] = []
    lifted_p: list[int] = []
    lifted_d: list[str] = []
    n_lo_ok = 0
    n_ref_match = 0
    n_masked = 0

    idx_to_c = ctx.fast_lo.chrom_list
    for c19, items in by_c19.items():
        pos_arr = np.array([it[0] for it in items], dtype=np.int64)
        ok_lo, q_ci, q_pos = ctx.fast_lo.lift_batch(c19, pos_arr)
        for i, (ok_i, ci, p38) in enumerate(zip(ok_lo, q_ci, q_pos)):
            if not ok_i:
                continue
            c38 = idx_to_c[int(ci)]
            if not ctx.guard.allow_chrom(c38):  # STRICT GUARD
                continue
            n_lo_ok += 1
            p38_i = int(p38)
            s38 = ctx.hg38_seqs[c38]
            if p38_i < 160 or p38_i >= len(s38) - 160:
                continue
            if s38[p38_i] != items[i][2]:
                continue
            n_ref_match += 1
            if not ctx.win_ok[c38][p38_i]:
                continue
            n_masked += 1
            lifted_c.append(c38)
            lifted_p.append(p38_i)
            lifted_d.append(items[i][1])

    # Cross-donor exact-locus recurrence filter (removes germline SV polymorphisms / recurrent mapping artifacts)
    locus_donors: dict[tuple[str, int], set[str]] = defaultdict(set)
    for c38, p38_i, don in zip(lifted_c, lifted_p, lifted_d):
        locus_donors[(c38, p38_i)].add(don)
    recurrent_loci = {k: len(v) for k, v in locus_donors.items() if len(v) >= 2}
    top_rec = sorted(recurrent_loci.items(), key=lambda kv: -kv[1])[:10]

    uniq_c: list[str] = []
    uniq_p: list[int] = []
    uniq_d: list[str] = []
    n_rec_removed = 0
    for c38, p38_i, don in zip(lifted_c, lifted_p, lifted_d):
        if (c38, p38_i) in recurrent_loci:
            n_rec_removed += 1
            continue
        uniq_c.append(c38)
        uniq_p.append(p38_i)
        uniq_d.append(don)

    p_np = np.array(uniq_p, dtype=np.int64)
    keep = thin_events_per_donor(uniq_c, p_np, uniq_d, min_dist=200, seed=seed)
    pos_by_c: dict[str, list[int]] = defaultdict(list)
    don_by_c: dict[str, list[str]] = defaultdict(list)
    all_dons: list[str] = []
    for k_i in np.flatnonzero(keep):
        c38 = uniq_c[k_i]
        pos_by_c[c38].append(int(p_np[k_i]))
        don_by_c[c38].append(uniq_d[k_i])
        all_dons.append(uniq_d[k_i])

    out_p: dict[str, np.ndarray] = {}
    out_d: dict[str, list[str]] = {}
    for c38, plist in pos_by_c.items():
        arr_p = np.array(plist, dtype=np.int64)
        ord_i = np.argsort(arr_p)
        out_p[c38] = arr_p[ord_i]
        dlist = don_by_c[c38]
        out_d[c38] = [dlist[int(j)] for j in ord_i]

    pwr = summarize_power_and_donors(all_dons)
    qc = {
        "n_hg19": n_hg19,
        "n_hg38_liftover_ok": n_lo_ok,
        "n_hg38_refmatch": n_ref_match,
        "refmatch_frac": round(n_ref_match / max(n_lo_ok, 1), 4),
        "n_hg38_whole147_masked": n_masked,
        "n_recurrent_loci_removed": len(recurrent_loci),
        "n_events_removed_recurrent": n_rec_removed,
        "top_recurrent_loci": [{"chrom": k[0], "pos38": k[1], "n_donors": cnt} for k, cnt in top_rec],
        "n_thinned_200bp": pwr["n_events"],
        **pwr,
    }
    return out_p, out_d, qc


def main() -> None:
    t_start = time.time()
    guard = load_split_guard(("DEV",), verify_sha256=True)
    raw_sub, guard_counts = _extract_hg19_arm_a_substrates(guard)
    ctx = load_dev_chromatin_context(guard, mask_radii=(12, 15))

    print("[armA] Lifting hg19 -> hg38, applying whole-147bp masks & 200-bp thinning...", flush=True)
    arms_lifted: dict[str, tuple[dict, dict, dict]] = {}
    for group_name, arm_dict in raw_sub.items():
        for arm_name, items in arm_dict.items():
            key = f"{group_name}__{arm_name}"
            p_c, d_c, qc = _lift_mask_thin_arm(ctx, items, seed=400 + len(arms_lifted))
            arms_lifted[key] = (p_c, d_c, qc)
            print(
                f"   {key:30s}: hg19={qc['n_hg19']:7,d} | refmatch={qc['refmatch_frac']:.4f} | "
                f"DEV_thinned={qc['n_thinned_200bp']:6,d} | donors={qc['n_donors']:4d} (eff={qc['kish_N_donors_eff']:6.1f})",
                flush=True,
            )

    # Evaluate single arms in A2
    a2_data = {}
    a2_single = {}
    a2_curves = {}
    for key, (p_c, d_c, qc) in arms_lifted.items():
        arm_d = collect_a2_arm_data(ctx, key, p_c, d_c)
        a2_data[key] = arm_d
        do_shift = key in ("pcawg__TMEJ_mid", "pcawg__cNHEJ_mid", "hmf__ecDNA", "hmf__Non_ecDNA_amplicon", "sv__SV_MH2_10", "sv__SV_MH0")
        a2_single[key] = summarize_a2_single_arm(ctx, arm_d, run_shift_null=do_shift, seed=6000 + len(a2_single) * 17)
        a2_curves[key] = {
            "r_rot_4mer": [round(float(x), 5) for x in arm_d.r_rot_4mer],
            "r_rot_7mer": [round(float(x), 5) for x in arm_d.r_rot_7mer],
            "r_trans_4mer": [round(float(x), 5) for x in arm_d.r_trans_4mer],
        }

    # Evaluate primary within-cohort paired donor-cluster swap contrasts
    contrasts_spec = [
        ("pcawg_TMEJ_vs_cNHEJ_mid", "pcawg__TMEJ_mid", "pcawg__cNHEJ_mid", True, True),
        ("pcawg_TMEJ_vs_cNHEJ_raw", "pcawg__TMEJ_raw", "pcawg__cNHEJ_raw", True, False),
        ("pcawg_TMEJ_vs_cNHEJ_del5_20_mid", "pcawg__TMEJ_del5_20_mid", "pcawg__cNHEJ_del5_20_mid", True, False),
        ("pcawg_TMEJ_mh0tins_vs_cNHEJ_mid", "pcawg__TMEJ_mh0_tins_mid", "pcawg__cNHEJ_mid", True, False),
        ("hmf_ecDNA_vs_BFB", "hmf__ecDNA", "hmf__BFB", False, True),
        ("hmf_ecDNA_vs_Linear", "hmf__ecDNA", "hmf__Linear", False, True),
        ("hmf_ecDNA_vs_NonEcDNA_Amplicon", "hmf__ecDNA", "hmf__Non_ecDNA_amplicon", False, True),
        ("hmf_TMEJ_vs_cNHEJ", "hmf__HMF_TMEJ", "hmf__HMF_cNHEJ", False, True),
        ("sv_MH2_10_vs_MH0", "sv__SV_MH2_10", "sv__SV_MH0", True, True),
    ]

    a2_contrasts = {}
    a1_contrasts = {}
    for cname, k_x, k_y, paired_only, do_a1 in contrasts_spec:
        print(f"[armA] Evaluating within-cohort contrast: {cname}...", flush=True)
        ax, ay = a2_data[k_x], a2_data[k_y]
        a2_contrasts[cname] = {
            "7mer": compare_a2_donor_swap(ax, ay, use_7mer=True, n_perm=1000, seed=7000 + len(a2_contrasts) * 23, paired_only=paired_only),
            "4mer": compare_a2_donor_swap(ax, ay, use_7mer=False, n_perm=1000, seed=7500 + len(a2_contrasts) * 23, paired_only=paired_only),
        }
        if do_a1:
            px, dx, _ = arms_lifted[k_x]
            py, dy, _ = arms_lifted[k_y]
            a1_contrasts[cname] = evaluate_a1_arm_pair(ctx, px, dx, py, dy, mask_radii=(12, 15), seed=5000 + len(a1_contrasts) * 50, paired_only=paired_only)

    print("[armA] Running oracle-fail calibration checks...", flush=True)
    oracles = run_oracle_fail_checks(ctx)

    kept_chroms = set(ctx.hg38_seqs.keys())
    for p_c, _, _ in arms_lifted.values():
        kept_chroms.update(p_c.keys())
    val_dev_kept = sum(1 for c in kept_chroms if guard.chrom_to_split.get(c) == "VAL_DEV")
    vault_final_kept = sum(1 for c in kept_chroms if guard.chrom_to_split.get(c) == "VAULT_FINAL")
    if val_dev_kept != 0 or vault_final_kept != 0:
        raise RuntimeError(f"Vault leak detected: val_dev={val_dev_kept}, vault_final={vault_final_kept}")

    out = {
        "gate": "Gate_0_Arm_A",
        "split": "DEV_ONLY",
        "wall_time_sec": round(time.time() - t_start, 2),
        "guard_telemetry": {
            "val_dev_chroms_seen": val_dev_kept,
            "vault_final_chroms_seen": vault_final_kept,
            **guard_counts,
        },
        "dyad_stats": {
            **ctx.dyad_stats,
            "dyad_ww_phi_deg": ctx.dyad_ww_phi_deg,
            "mouse_template_M12_fisher_gain": round(ctx.mouse_templates[12]["fisher_gain_12_vs_ww"], 3),
            "mouse_template_M15_fisher_gain": round(ctx.mouse_templates[15]["fisher_gain_12_vs_ww"], 3),
        },
        "axes": {
            "d_rot_147": T_BASE_147.astype(int).tolist(),
            "d_trans_301": T_TRANS_301.astype(int).tolist(),
            "all_freqs_63": [round(float(f), 8) for f in ALL_FREQS],
            "n_on": int(N_ON),
            "dyad_ww_profile_146": [round(float(x), 6) for x in ctx.dyad_ww_profile],
        },
        "qc_and_power": {k: v[2] for k, v in arms_lifted.items()},
        "a2_single_arms": a2_single,
        "a2_contrasts": a2_contrasts,
        "a1_contrasts": a1_contrasts,
        "a2_curves": a2_curves,
        "oracle_fail_checks": oracles,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"[armA] Wrote {OUT_JSON} in {out['wall_time_sec']}s")


if __name__ == "__main__":
    main()
