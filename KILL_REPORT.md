# `Gate 0` Fast-Kill Report (`KILL_REPORT.md`) — `chromatin-repair`

> **Verdict:** **CLEAN FAST-KILL AT `Gate 0` (`DEV` ONLY — \$0 AWS SPEND)** per [`docs/SCIENTIFIC_BLUEPRINT.md`](docs/SCIENTIFIC_BLUEPRINT.md) §4 and [`AGENTS.md`](AGENTS.md) §3 Mode A.4.
> **Vault Status:** **`VAL_DEV` = 100% SEALED (`val_dev_chroms_seen == 0`) | `VAULT_FINAL` = 100% SEALED (`vault_final_chroms_seen == 0`)** across all runs, enforced by [`src/split_guard.py`](src/split_guard.py) and [`splits/SPLIT_PROTOCOL.md`](splits/SPLIT_PROTOCOL.md).

---

## 1. Pre-Registered `Gate 0` Criterion & Outcome

[`docs/SCIENTIFIC_BLUEPRINT.md`](docs/SCIENTIFIC_BLUEPRINT.md) §4 set a strict zero-download `DEV` advancement bar:
> *"Promote to full `SANDBOX` climb (`v0.2+`) ONLY if at least one within-cohort contrast (`TMEJ vs c-NHEJ`, `ecDNA vs BFB/linear`, or `SBS13 C>G vs SBS2 C>T`) shows strong, donor-replicated rotational or translational divergence ($p_{\text{swap}} \le 0.01$, $R_{\text{nb}} \ge 3$, visually verified on Stipulation-S1 plots!)."*

Neither **Arm A** nor **Arm B** cleared this threshold on `DEV` after `4-mer`/`7-mer` sequence conditioning, central motif masking (`M = 10/12/15 bp`), cross-donor recurrent-locus deduplication, and variance-stabilized donor-cluster swap testing.

---

## 2. Quantitative `DEV` Summary (`Gate 0`, Zero Downloads)

### Arm A — `TMEJ/Polθ` vs. `c-NHEJ` & `ecDNA` Closure ([`results/gate0_armA_summary.json`](results/gate0_armA_summary.json))
| Within-Cohort Contrast (`7-mer` A2 / `M=12` A1) | Paired Donors (`D`) | `N_x` / `N_y` (Rotational) | `A2` `\|ΔZ\|` (`R_nb`) | `A2` `p_f0` (`p_FWER`) | `A2` `Δlog2(C/L)` (`p_swap`) | `A1` `M=12` `R_nb` (`p_f0`) |
|---|---:|---:|---:|---:|---:|---:|
| **`PCAWG TMEJ vs c-NHEJ` (MH-mid)** | 111 | 429 / 356 | 0.2259 (`1.050`) | 0.1868 (`0.0120`) | +0.2235 (`0.2098`) | 0.421 (`0.1059`) |
| **`PCAWG TMEJ vs c-NHEJ` (`DEL 5..20 bp`)** | 88 | 241 / 247 | 0.1825 (`1.257`) | 0.4705 (`0.1429`) | +0.3324 (`0.1449`) | — |
| **`HMF ecDNA vs BFB`** | 143 | 153 / 113 | 0.4554 (`0.908`) | 0.0440 (`0.0799`) | +0.6760 (`0.0550`) | 0.387 (`0.5664`) |
| **`HMF ecDNA vs Non-ecDNA Amplicon`** | 215 | 153 / 242 | 0.3521 (`0.512`) | 0.0959 (`0.1728`) | +0.4912 (`0.1009`) | 0.094 (`0.8272`) |
| **`HMF TMEJ vs c-NHEJ`** | 154 | 41 / 217 | 0.0858 (`0.125`) | 0.9441 (`0.8791`) | +0.0149 (`0.9750`) | 0.443 (`0.4146`) |
| **`PCAWG SV MH 2–10 vs MH 0`** | 533 | 1,516 / 3,981 | 0.0858 (`1.340`) | 0.1848 (`0.1938`) | -0.0439 (`0.5724`) | 0.803 (`0.3726`) |

- **Post-filter `N` collapse & structural ceiling:** Under the strict cross-repo `DEV` intersection (`11` autosomes × `DEV` donors, whole-147bp `umap + non-rmsk + non-TRF`), `HMF ecDNA` retains only `363` thinned breakends (`153` inside `[-73..+73]` dyad windows across `75` patients), and `PCAWG` paired `TMEJ vs c-NHEJ` retains `429 vs 356` dyad-window events across `111` shared donors. No contrast approaches $R_{\text{nb}} \ge 3$ or visual 10.3-bp phasing ([`results/fig_gate0_armA_stipulation_s1.png`](results/fig_gate0_armA_stipulation_s1.png)).

### Arm B — `REV1` (`SBS13 C>G`) vs. `SBS13 C>A` vs. `SBS2 C>T` ([`results/gate0_armB_summary.json`](results/gate0_armB_summary.json))
- **High event counts, low effective donor $N$:** `47,107` raw `DEV` APOBEC SNVs (`refmatch = 1.0000`, HeLa OK-Seq RFD lag/lead = `1.46x`) yielded `12,339` thinned `SBS13 C>G` (`67` donors, `N_eff = 9.7`), `1,527` `SBS13 C>A` (`14` donors, `N_eff = 5.34`), and `18,303` `SBS2 C>T` (`70` donors, `N_eff = 8.36`).
- **Rotational signal is completely flat (`A2` `7-mer` & `A1` `M=10 bp`):**
  - Single-arm `A2` (`7-mer`): `SBS13 C>G` `amp = 0.0095`, `R_nb = 0.148` (`p_shift = 0.846`); `SBS13 C>A` `amp = 0.1016`, `R_nb = 0.421` (`p_shift = 0.466`); `SBS2 C>T` `amp = 0.0121`, `R_nb = 0.340` (`p_shift = 0.581`).
  - Paired **`SBS13 C>G vs SBS2 C>T`** (`D=48`, `N_eff=7.12`, `4,282 vs 5,820`): `A2` `|ΔZ| = 0.0179`, `R_nb = 0.504`, `p_f0 = 0.8591`, `p_FWER = 0.8591` (`TCN`-matched `p_f0 = 0.996`); `A1` (`M=10 bp`) `R_nb = 1.754`, `p_f0 = 0.6613`, `p_FWER = 0.3257`.
  - Paired **`SBS13 C>G vs SBS13 C>A`** (`D=14`, `N_eff=5.28`): `A2` `|ΔZ| = 0.1103`, `R_nb = 0.538`, `p_f0 = 0.4685` ([`results/fig_gate0_armB_stipulation_s1.png`](results/fig_gate0_armB_stipulation_s1.png)).
- **Translational (`[-150..+150]` `core vs linker`) is sub-threshold:** Overall `SBS13 C>G vs SBS2 C>T` `Δlog2(C/L) = +0.1052` (`p_swap = 0.0639`; `TCN`-reweighted `p_swap = 0.0639`; pooled kataegis-free thinning `p_swap = 0.0749`). Exploratory sub-strata (`YTCA` `+0.2933, p=0.0160`; `RFD_lagging` `+0.2575, p=0.0250`; `SBS13 C>A vs C>T` `+0.2179, p=0.0130`) neither clear $p_{\text{swap}} \le 0.01$ nor survive low effective donor counts (`N_eff = 5.1–7.8`).

---

## 3. Two Mirages Caught & Eliminated During `Gate 0` (Governance Proof)

1. **Cross-donor recurrent-breakpoint spike mirage (Arm A HMF):** Before unique-locus filtering, `hmf__Non_ecDNA_amplicon` contained 7 exact `(chr, pos38)` loci shared across multiple HMF samples (`82` events), producing two isolated `O/E` spikes (`19.31` at `d=+32`, `17.56` at `d=+61`) and a fake `p_f0 = 0.001` (`R_nb = 0.985`) contrast vs `ecDNA`. Filtering out multi-donor recurrent loci eliminated the spikes (`max O/E = 4.925`) and collapsed the contrast to `p_f0 = 0.0959`.
2. **Unbalanced translational donor-swap scaling bug (caught by fresh internal review subagent):** `_compare_trans_donor_swap` initially omitted `sd_sc = sqrt((1/nx + 1/ny) / (1/pnx + 1/pny))`, inflating significance on 8:1 unbalanced contrasts (`SBS13 C>A vs C>T` `p = 0.005 -> 0.0130`; `YTCA` `p = 0.0090 -> 0.0160`).
3. **All 3 Oracle-Fail Safeguards Passed:** Unmasked `M=0` (`snr_z = 53.2–55.0` vs `M=10/12` `0.28–1.25`), unconditioned `flat E` (`R_nb = 3.46–7.95` vs `7-mer` `0.76–0.92`), and naive event-level shuffling (`FPR = 0.97–0.98` vs donor-cluster swap `0.015–0.030`) all failed calibration as designed when safeguards were disabled.

---

## 4. Conclusion
Both biological arms (`TMEJ vs c-NHEJ` / `ecDNA vs BFB/linear` and `REV1 SBS13 C>G vs SBS2 C>T`) show **no replicable 10.3-bp nucleosome rotational divergence** (and no decisive translational divergence) on `DEV` once local sequence context, central microhomology/epistasis windows, recurrent breakpoints, and donor clustering are properly controlled. Per `Gate 0` fast-kill discipline, we close `chromatin-repair` cleanly at `v0.1` with **\$0 AWS spend** and **both `VAL_DEV` and `VAULT_FINAL` permanently untouched**.
