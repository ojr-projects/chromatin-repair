# Cross-Repo Split-Intersection Protocol & Vault Manifest (`splits/SPLIT_PROTOCOL.md`)

> **Two-Vault Split Law (`AGENTS.md` §2.3 & `SCIENTIFIC_BLUEPRINT.md` §3):**
> `VAL_DEV` and `VAULT_FINAL` remain physically sealed and untouched throughout `Mode A — SANDBOX`.
> Every parser loop MUST execute `ChromatinRepairSplitGuard` exclusion checks as its **very first statement** on BOTH the chromosome axis and the donor/sample axis (and on BOTH breakends `c1, c2` of every junction/SV).

---

## 1. Orthogonal Axis 1 — Chromosome Split (Inherited from `weft-phase`, `AUDIT 3` Accepted `eb6ae29`)

| Split | Chromosomes (`hg38` / `hg19`) | Count | Status |
|---|---|---:|---|
| **`DEV`** | `chr1, chr3, chr5, chr7, chr9, chr11, chr13, chr15, chr17, chr19, chr22` | 11 | `OPEN (SANDBOX)` |
| **`VAL_DEV`** | `chr4, chr6, chr12, chr14, chr18, chr21` | 6 | **`SEALED (AUDIT 2 ONLY)`** |
| **`VAULT_FINAL`** | `chr2, chr8, chr10, chr16, chr20` | 5 | **`SEALED (AUDIT 3 ONLY)`** |

*Sex, mitochondrial, and unplaced contigs (`chrX`, `chrY`, `chrM`, `*_random`, `chrUn*`) are excluded.*

---

## 2. Orthogonal Axis 2 — Donor / Sample Splits (Inherited from `eccdna_investigation` & `03_weft_repair`, Both `AUDIT 3` Cleared)

### Arm A (`TMEJ` vs `c-NHEJ` & `ecDNA` Closure)
- **PCAWG (`eccdna_investigation` `v0.5.4`, `AUDIT 3` `c966359`):**
  - `DEV`: **1551** donors (1619 aliquots)
  - `VAL_DEV` (SEALED): **516** donors (533 aliquots)
  - `VAULT_FINAL` (SEALED): **516** donors (551 aliquots)
- **HMF `AmpliconRepository` (`eccdna_investigation` `v0.6.1`):**
  - `DEV`: **1314** patients
  - `VAL_DEV` (SEALED): **439** patients
  - `VAULT_FINAL` (SEALED): **439** patients *(Note: spent upstream in `eccdna_investigation v0.6.1` on intra-amplicon MMBIR; remains **100% SEALED inside `chromatin-repair`** for the orthogonal 3D chromatin-geometry axis.)*

### Arm B (`REV1` `SBS13 C>G` vs `SBS13 C>A` vs `SBS2 C>T`)
- **PCAWG (`WEFT` / `03_weft_repair`, `AUDIT 3` `e5e9b5e`):**
  - `DEV` (`discovery`): **988** donors
  - `VAL_DEV` (`validation`, SEALED): **963** donors
  - `VAULT_FINAL` (`nonPCAWG` WGS, SEALED): **untouched / never opened in `SANDBOX`**

---

## 3. Cross-Repo Intersection Invariants
1. **Strict Dual-Axis `DEV` Intersection:** During `SANDBOX` and `AUDIT 1`, an event is admissible ONLY if `guard.allow_chrom(c)` (for both `c1` and `c2` on junctions/SVs) AND `guard.allow_arm*_donor/sample(id)` are BOTH true.
2. **Post-Filter Power Check (`META_PLAN.md` §3.7 Rule 1):** `Gate 0` reports exact post-intersection `N_DEV` and `N_donors,eff` for every Arm A and Arm B substrate before promoting beyond `Gate 0`.
3. **Physical Vault Non-Access:** Files belonging exclusively to `VAL_DEV` or `VAULT_FINAL` (`nonpcawg/`, `cohorts/validation/`, `valdev_dyads`, `vault_dyads`) are never opened during `SANDBOX`.

---

## 4. SHA256 Integrity Ledger

| Artifact | SHA256 |
|---|---|
| `weft-phase/splits/human_chrom_splits.tsv` | `ca1cb6c2bdfa6805391d2cb7ce2fa010b98b389c11eaa83b1c89b61dacb58338` |
| `eccdna_investigation/splits/pcawg_donor_splits.tsv` | `9328042397a953fd4028fb359884e335c9d336c8903938d9e4bb0944e9371f2a` |
| `eccdna_investigation/splits/pcawg_aliquot_splits.tsv` | `13d904d2c0a2ea4b64ffd412a718dfa24111420882ce9797405c007d4d194e78` |
| `eccdna_investigation/splits/hmf_amplicon_splits.tsv` | `5c16489d065dff5b797ceb6598c931ab60f2adefda5b6148f7efb4fd87f44253` |
| `WEFT/benchmarks/splits/pcawg_donor_split_v1.tsv` | `854ecdf287326dc16b7497f35b71e8d12a55a9299a8a95473eb7e37902631e2c` |
| `src/split_guard.py` | `ac948873fb25a047ce2255a2fd39d2c7acc44a33b713a29865bcd7727544675a` |
| `scripts/build_splits.py` | `5919a3b2c97507a154b4b1987fb10764497d0ab0ba8e1df74d749a2695aff903` |
