# `SANDBOX` Lab Notebook (`LAB_NOTEBOOK.md`) — `chromatin-repair`

> **Purpose (`AGENTS.md` §3):** Chronological log of every `SANDBOX` iteration on **`DEV` ONLY** (zero downloads for `Gate 0`!). Every quantitative entry MUST record: (1) hypothesis / masking & conditioning spec, (2) script & commit, (3) donor-swap null & oracle-fail calibration, (4) within-cohort contrast metrics + Stipulation-S1 plot path, (5) fresh internal code/data review findings, and (6) decision / fast-kill check.
> **`VAL_DEV` and `VAULT_FINAL` (and `HMF VAULT_FINAL`) remain strictly sealed throughout `SANDBOX`.**

---

## Entry 000 — 2026-12-04 — Repository Scaffolded (`v0.0`, On Hold Pending Upstream `AUDIT 3`)
- **Mandate:** Bridge `weft-phase` (`WEFT-Phase-MC` masked rank-12 rotational spectrometer + `-1 bp` `GSE296340` dyads), `eccdna_investigation` (`juncmech v0.5.4` per-junction `TMEJ` vs `c-NHEJ` & `ecDNA` posteriors), and `03_weft_repair` (`SBS13 C>G` `REV1` bypass) into two zero-download `DEV` biological arms:
  - **Arm A:** Chromatin rotational (`M=12..15 bp`) & translational (`SHL`/linker-vs-core) geometry of `TMEJ/Polθ` vs `c-NHEJ` and `ecDNA` vs `BFB`/linear closure junctions.
  - **Arm B:** Chromatin rotational phase (`M=6..10 bp`) of `REV1` (`SBS13 C>G`) vs `SBS13 C>A` vs `SBS2 C>T`.
- **Next:** Hold strictly untouched until O.J.R. confirms `weft-phase` and `eccdna_investigation` have completed `AUDIT 3`, then lock `splits/SPLIT_PROTOCOL.md` (cross-repo split intersection) and execute the 1-hour `Gate 0` smoke!

---

## Entry 001 — 2026-12-06 — `Gate 0` Local `DEV` Smoke (`v0.1`, Zero Downloads, Clean Fast-Kill)
1. **Hypothesis, Masking & Conditioning Spec:**
   - Locked cross-repo `DEV`-only dual-axis guard (`splits/SPLIT_PROTOCOL.md`, `src/split_guard.py`, `c3ab106`): `11` `weft-phase` `DEV` autosomes × `eccdna_investigation` `DEV` donors/samples (Arm A) and `03_weft_repair` `discovery` donors (Arm B); `VAL_DEV` and `VAULT_FINAL` physically untouched (`val_dev_chroms_seen = 0`, `vault_final_chroms_seen = 0`).
   - Enforced `hg19 -> hg38` `+`-strand liftover (`refmatch = 0.9999–1.0000`), whole-147bp `umap k50 == 1.0` + non-RepeatMasker + non-TRF masking (`1,227,165` `GSE296340` `-1 bp` `DEV` dyads), cross-donor exact-locus deduplication, `200-bp` within-donor thinning, MH-midpoint centering (`(p_right - q_left)//2`) for Arm A, `M = 12/15 bp` (Arm A) and `M = 6/10 bp` (Arm B) masked GLS rank-12 `A1`, `4-mer` + `7-mer` rotational `A2`, `[-150..+150]` nearest-dyad `4-mer` translational `A2`, and `TCN`-reweighted / `YTCA`/`RTCA` / HeLa `OK-Seq` `RFD` controls for Arm B.
2. **Scripts & Commits:**
   - Split lock: `scripts/build_splits.py`, `scripts/test_split_guard.py`, `src/split_guard.py` (`c3ab106`).
   - `Gate 0` pipeline: `src/chromatin_core.py`, `scripts/gate0_armA_repair_chromatin.py` (`327.73s` final run), `scripts/gate0_armB_rev1_chromatin.py` (`209.15s` final run, HeLa RFD lag/lead ratio `1.46x`), `scripts/plot_gate0_stipulation_s1.py`.
3. **Donor-Swap Null & Oracle-Fail Calibration:**
   - All 3 oracle-fail checks passed in both arms: (1) unmasked `M=0` leaked central motif (`amp = 0.1156–0.1206`, `snr_z = 53.2–55.0`) while masked `M=10/12` suppressed it (`0.0026–0.0035`, `snr_z = 0.28–1.25`); (2) unconditioned `flat E` gave `R_nb = 3.46–7.95` on AT-biased `DEV` sites while `7-mer` conditioning gave `0.76–0.92`; (3) naive event-level shuffling on unbalanced donor-clustered draws gave `FPR = 0.97–0.98` vs `0.015–0.030` under donor-cluster swaps.
4. **Within-Cohort Contrast Metrics & Stipulation-S1 Plot Paths:**
   - **Arm A (`results/gate0_armA_summary.json`, `results/fig_gate0_armA_stipulation_s1.png`):**
     - `PCAWG TMEJ vs c-NHEJ` (MH-mid, paired `D=111`, `429 vs 356` rot): `A2` `7-mer` `|ΔZ|=0.2259`, `R_nb=1.050`, `p_f0=0.1868`, `p_FWER=0.0120`; `DEL 5..20bp` (`D=88`): `R_nb=1.257`, `p_f0=0.4705`, `p_FWER=0.1429`; translational `Δlog2(C/L)=+0.2235` (`p=0.2098`); `A1` `M=12` `R_nb=0.421` (`p_f0=0.1059`).
     - `HMF ecDNA vs BFB` (`D=143`, `153 vs 113`): `A2` `7-mer` `R_nb=0.908`, `p_f0=0.0440`, `p_FWER=0.0799`; translational `Δlog2(C/L)=+0.6760` (`p=0.0550`); `HMF ecDNA vs Non-ecDNA` (`D=215`, `153 vs 242`): `A2` `R_nb=0.512`, `p_f0=0.0959`, translational `p=0.1009`.
     - `PCAWG SV MH 2–10 vs MH 0` (`D=533`, `1,516 vs 3,981`): `A2` `R_nb=1.340`, `p_f0=0.1848`, translational `p=0.5724`.
   - **Arm B (`results/gate0_armB_summary.json`, `results/fig_gate0_armB_stipulation_s1.png`):**
     - `SBS13 C>G vs SBS2 C>T` (paired `D=48`, `N_eff=7.12`, `4,282 vs 5,820` rot): `A2` `7-mer` `|ΔZ|=0.0179`, `R_nb=0.504`, `p_f0=0.8591`, `p_FWER=0.8591` (`TCN`-reweighted `p_f0=0.9960`); `A1` `M=10` `R_nb=1.754`, `p_f0=0.6613`, `p_FWER=0.3257`; translational `Δlog2(C/L)=+0.1052` (`p=0.0639`; `YTCA` `p=0.0160`; `RFD_lagging` `p=0.0250`).
     - `SBS13 C>G vs SBS13 C>A` (`D=14`, `N_eff=5.28`): `A2` `|ΔZ|=0.1103`, `R_nb=0.538`, `p_f0=0.4685`, translational `p=0.5784`.
5. **Fresh Internal Code & Data Integrity Review Findings (`Code and Data Integrity Reviewer` subagent):**
   - Caught & fixed missing `sd_sc` variance-stabilization scaling in `_compare_trans_donor_swap` (`src/chromatin_core.py:1161-1169`), which had deflated null SD on 8:1 unbalanced translational contrasts (`SBS13 C>A vs C>T` `p=0.005 -> 0.0130`).
   - Replaced static `0` literals in `guard_telemetry` with runtime assertions and counts of retained `DEV` chromosomes across `ctx.hg38_seqs` and all lifted arms.
   - Flagged `SNOWMAN` +/-1–3 bp BEDPE jitter on `PCAWG SV` (`SV_MH2_10 vs SV_MH0` treated as secondary/noisy) and verified all 5 checklist axes (`test_split_guard.py` + `py_compile` passing). Both Arm A, Arm B, and Stipulation-S1 plots were re-run after all edits.
6. **Decision / Fast-Kill Check:**
   - Neither Arm A nor Arm B met the `Gate 0` promotion bar (`p_swap <= 0.01` and `R_nb >= 3`, visually verified on Stipulation-S1 plots). Executing clean fast-kill in [`KILL_REPORT.md`](KILL_REPORT.md) for **\$0 AWS spend**, keeping `VAL_DEV` and `VAULT_FINAL` 100% sealed.
