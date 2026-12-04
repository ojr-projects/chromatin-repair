# Scientific Blueprint — `chromatin-repair` (Chromatin Geometry of DNA Breakage, Repair-Pathway Choice, `ecDNA` Closure & `REV1` Bypass)

> **Activation Gate:** Do **NOT** begin execution until **`weft-phase`** and **`eccdna_investigation`** have both completed `AUDIT 3` (strictly read-only imports of their frozen engines and split manifests thereafter!).

---

## 1. Scientific Premise: The Untouched Bridge Between Two Confirmed Engines

Two independently confirmed engines sit side by side locally with **zero new downloads required** for initial `DEV` discovery:
1. **`WEFT-Phase-MC` (from `weft-phase`):** Measures both **map-free sequence-encoded 10.3-bp rotational phasing (`A1`: Kirchhoff rank-12 masked-GLS at `M = 6..15 bp`)** and **physical nucleosome dyad overlay (`A2`: exact `O/E` on `-1 bp` symmetry-corrected `GSE296340` HeLa interphase chemical dyads + `SHL` translational profiles)**, calibrated with conditional $k$-mer controls and donor/chromosome block nulls.
2. **`juncmech` `v0.5.4` (from `eccdna_investigation`, `AUDIT 3 CLEARED`):** Assigns every assembly-exact somatic deletion, `delins`, SV, or focal-amplicon closure junction calibrated posteriors over `c-NHEJ`, `TMEJ/Polθ`, `SSA/NAHR`, `MMBIR`, and `Artifact/Repeat` with strict `umap k50 == 1.0` + RepeatMasker guards.

**The Unasked Biological Question:** *Does 3D nucleosome wrapping (rotational minor-groove phase `IN`/`OUT` + linker-vs-core translational occupancy + `SHL` docking) physically steer which DNA repair/bypass pathway acts at a lesion or break?*

---

## 2. Two Crisp Primary Biological Arms (`DEV`-First, Fast-Kill Friendly!)

### Arm A — Nucleosome Rotational & Translational Geometry of `TMEJ/Polθ` vs. `c-NHEJ` & `ecDNA` Closure
- **Inputs (All Cached Locally):**
  - `PCAWG` somatic deletions / `delins` / SVs scored by frozen `juncmech v0.5.4` (high-confidence `P(TMEJ) >= 0.8` vs. `P(c-NHEJ) >= 0.8`, strictly excluding `Artifact/Repeat`, `umap k50 == 1.0`, non-RepeatMasker, non-TRF);
  - `AmpliconRepository` (`PCAWG` + `HMF` `DEV` only — **respecting `HMF VAULT_FINAL` seal!**) focal-amplicon closure junctions (`ecDNA` vs. `BFB` vs. linear amplicons, stratified by `juncmech` pathway posterior).
- **Measurements (`WEFT-Phase-MC`):**
  1. **Masked Map-Free `A1` (`M = 12..15 bp`):** Masks out the central breakend + exact/gapped MH + local `TINS` zone so microhomology composition cannot leak into `10.3 bp` flanking periodicity!
  2. **Physical Dyad Overlay `A2` (`GSE296340` `-1 bp` HeLa chemical dyads):** Compare `A_rot`, rotational phase $\hat{\phi}_{A2}$, and **core-vs-linker / `SHL` translational enrichment** directly between `TMEJ/Polθ` and `c-NHEJ` (and `ecDNA` vs. `BFB`/linear) via exact **within-cohort paired contrast (`dd` / donor-cluster swap)**!
- **Built-in Controls & Safeguards:**
  - Never rescue a null `TMEJ vs c-NHEJ` within-cohort contrast using vs-background hits!
  - Condition on `4-mer`/`7-mer` breakend context + GC deciles + replication timing + donor-cluster bootstrap (`N_donors,eff`).
  - Mandatory **Stipulation-S1 phasing plots** (`weft-phase` Rule 11) overlaying `TMEJ`, `c-NHEJ`, and `ecDNA` directly against `GSE296340` dyad profiles!

### Arm B — Nucleosome Rotational Phase of `REV1` (`SBS13 C>G`) vs. `SBS13 C>A` vs. `SBS2 C>T`
- **Inputs (All Cached Locally):** `PCAWG` APOBEC-enriched tumors (`P >= 0.70`) split cleanly into **`SBS13 C>G`** (`REV1`-driven), **`SBS13 C>A`**, and **`SBS2 C>T`** (plus `YTCA` vs `RTCA` A3A/A3B stratification and `RFD` leading/lagging split from `03_weft_repair`).
- **Measurement:** Masked rank-12 `A1` (`M = 6..10 bp`, masking out `03_weft_repair`'s `+2..+8` downstream epistasis window!) + `A2` physical dyad overlay (`GSE296340`) testing exact **within-tumor paired rotational phase & amplitude contrast** $\Delta\hat{Z}(\text{SBS13 C>G} - \text{SBS2 C>T})$ and $\Delta\hat{Z}(\text{SBS13 C>G} - \text{SBS13 C>A})$.
- **Mechanistic Payoff:** Directly tests whether `REV1` translesion dCMP insertion across an AP site has a distinct 3D chromatin-accessibility requirement (`OUT` vs `IN` minor groove) compared to replicative bypass across uracil (`SBS2 C>T`) or Pol$\eta$/$\delta$ `C>A` bypass (`SBS13 C>A`)!

---

## 3. Strict Cross-Repo Split-Intersection Vault Law (CRITICAL!)

Because this repo intersects datasets from **`weft-phase`** (chromosome splits) and **`eccdna_investigation`** (donor splits), **we MUST prevent cross-repo vault leakage:**
1. **`DEV` (`SANDBOX` Hillclimbing):** Strictly **BOTH** `weft-phase` `DEV` chromosomes (`chr1,3,5,7,9,11,13,15,17,19,22`) **AND** `eccdna_investigation` / `PCAWG` `DEV` donors (and `HMF` `DEV` only for `AmpliconRepository` — **`HMF VAULT_FINAL` remains 100% SEALED**!).
2. **`VAL_DEV` (`AUDIT 2`):** Strictly disjoint chromosomes (`chr4,6,12,14,18,21`) and/or disjoint `VAL_DEV` donors — SHA256-locked in `splits/SPLIT_PROTOCOL.md` BEFORE any `DEV` signal run!
3. **`VAULT_FINAL` (`AUDIT 3`):** Strictly disjoint `VAULT_FINAL` chromosomes (`chr2,8,10,16,20`) & `VAULT_FINAL` donors — **never touched until `AUDIT 2` clears!**

---

## 4. Fast-Kill `Gate 0` (1-Hour Zero-Download Local `DEV` Smoke — After `AUDIT 3` Unlocks)
1. Measure exact post-filter `N_DEV` and `N_donors,eff` for Arm A (`TMEJ` vs `c-NHEJ` & `ecDNA` vs `BFB`/linear) and Arm B (`SBS13 C>G` vs `C>A` vs `SBS2 C>T`) under `M = 12/15 bp` masking + whole-147bp `umap + non-rmsk + non-TRF`.
2. Run both arms on `DEV` alongside donor-swap null controls, `k=1..7`-mer conditioning, and Stipulation-S1 plots:
   - **Promote to full `SANDBOX` climb (`v0.2+`)** ONLY if at least one within-cohort contrast (`TMEJ vs c-NHEJ`, `ecDNA vs BFB/linear`, or `SBS13 C>G vs SBS2 C>T`) shows strong, donor-replicated rotational or translational divergence ($p_{\text{swap}} \le 0.01$, $R_{\text{nb}} \ge 3$, visually verified on Stipulation-S1 plots!).
   - **Clean Fast-Kill (`KILL_REPORT.md`):** If both Arm A and Arm B are flat/indistinguishable within-cohort on `DEV` after `4-mer`/`7-mer` conditioning, document the crisp negative result in 1 page and stop for \$0 AWS spend!
