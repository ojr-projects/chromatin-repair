"""Generate and SHA256-lock splits/SPLIT_PROTOCOL.md from upstream AUDIT-3-cleared manifests.

Reads ONLY metadata split tables (zero mutation/outcome/vault files touched).
"""

from __future__ import annotations

import csv
import sys
from collections import Counter
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from src.split_guard import (
    ECC_HMF_SPLITS,
    ECC_PCAWG_ALIQUOT_SPLITS,
    ECC_PCAWG_DONOR_SPLITS,
    PROTOCOL_MD,
    WEFT_PCAWG_DONOR_SPLITS,
    WEFT_PHASE_CHROM_SPLITS,
    sha256_file,
)


def _count_tsv_splits(path: Path, col: str, mapping: dict[str, str] | None = None) -> Counter[str]:
    counts: Counter[str] = Counter()
    with path.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            val = row[col].strip()
            if mapping is not None:
                val = mapping.get(val, val)
            counts[val] += 1
    return counts


def _chroms_by_split(path: Path) -> dict[str, list[str]]:
    by_sp: dict[str, list[str]] = {"DEV": [], "VAL_DEV": [], "VAULT_FINAL": []}
    with path.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            by_sp[row["split"].strip()].append(row["chrom"].strip())
    return by_sp


def main() -> None:
    chroms = _chroms_by_split(WEFT_PHASE_CHROM_SPLITS)
    armA_donors = _count_tsv_splits(ECC_PCAWG_DONOR_SPLITS, "split")
    armA_aliquots = _count_tsv_splits(ECC_PCAWG_ALIQUOT_SPLITS, "split")
    armA_hmf = _count_tsv_splits(ECC_HMF_SPLITS, "split")
    armB_donors = _count_tsv_splits(
        WEFT_PCAWG_DONOR_SPLITS, "split", mapping={"discovery": "DEV", "validation": "VAL_DEV"}
    )

    ledger = [
        ("weft-phase/splits/human_chrom_splits.tsv", WEFT_PHASE_CHROM_SPLITS),
        ("eccdna_investigation/splits/pcawg_donor_splits.tsv", ECC_PCAWG_DONOR_SPLITS),
        ("eccdna_investigation/splits/pcawg_aliquot_splits.tsv", ECC_PCAWG_ALIQUOT_SPLITS),
        ("eccdna_investigation/splits/hmf_amplicon_splits.tsv", ECC_HMF_SPLITS),
        ("WEFT/benchmarks/splits/pcawg_donor_split_v1.tsv", WEFT_PCAWG_DONOR_SPLITS),
        ("src/split_guard.py", REPO_ROOT / "src" / "split_guard.py"),
        ("scripts/build_splits.py", Path(__file__).resolve()),
    ]

    rows_md = "\n".join(f"| `{name}` | `{sha256_file(path)}` |" for name, path in ledger)

    content = f"""# Cross-Repo Split-Intersection Protocol & Vault Manifest (`splits/SPLIT_PROTOCOL.md`)

> **Two-Vault Split Law (`AGENTS.md` §2.3 & `SCIENTIFIC_BLUEPRINT.md` §3):**
> `VAL_DEV` and `VAULT_FINAL` remain physically sealed and untouched throughout `Mode A — SANDBOX`.
> Every parser loop MUST execute `ChromatinRepairSplitGuard` exclusion checks as its **very first statement** on BOTH the chromosome axis and the donor/sample axis (and on BOTH breakends `c1, c2` of every junction/SV).

---

## 1. Orthogonal Axis 1 — Chromosome Split (Inherited from `weft-phase`, `AUDIT 3` Accepted `eb6ae29`)

| Split | Chromosomes (`hg38` / `hg19`) | Count | Status |
|---|---|---:|---|
| **`DEV`** | `{", ".join(chroms["DEV"])}` | {len(chroms["DEV"])} | `OPEN (SANDBOX)` |
| **`VAL_DEV`** | `{", ".join(chroms["VAL_DEV"])}` | {len(chroms["VAL_DEV"])} | **`SEALED (AUDIT 2 ONLY)`** |
| **`VAULT_FINAL`** | `{", ".join(chroms["VAULT_FINAL"])}` | {len(chroms["VAULT_FINAL"])} | **`SEALED (AUDIT 3 ONLY)`** |

*Sex, mitochondrial, and unplaced contigs (`chrX`, `chrY`, `chrM`, `*_random`, `chrUn*`) are excluded.*

---

## 2. Orthogonal Axis 2 — Donor / Sample Splits (Inherited from `eccdna_investigation` & `03_weft_repair`, Both `AUDIT 3` Cleared)

### Arm A (`TMEJ` vs `c-NHEJ` & `ecDNA` Closure)
- **PCAWG (`eccdna_investigation` `v0.5.4`, `AUDIT 3` `c966359`):**
  - `DEV`: **{armA_donors["DEV"]}** donors ({armA_aliquots["DEV"]} aliquots)
  - `VAL_DEV` (SEALED): **{armA_donors["VAL_DEV"]}** donors ({armA_aliquots["VAL_DEV"]} aliquots)
  - `VAULT_FINAL` (SEALED): **{armA_donors["VAULT_FINAL"]}** donors ({armA_aliquots["VAULT_FINAL"]} aliquots)
- **HMF `AmpliconRepository` (`eccdna_investigation` `v0.6.1`):**
  - `DEV`: **{armA_hmf["DEV"]}** patients
  - `VAL_DEV` (SEALED): **{armA_hmf["VAL_DEV"]}** patients
  - `VAULT_FINAL` (SEALED): **{armA_hmf["VAULT_FINAL"]}** patients *(Note: spent upstream in `eccdna_investigation v0.6.1` on intra-amplicon MMBIR; remains **100% SEALED inside `chromatin-repair`** for the orthogonal 3D chromatin-geometry axis.)*

### Arm B (`REV1` `SBS13 C>G` vs `SBS13 C>A` vs `SBS2 C>T`)
- **PCAWG (`WEFT` / `03_weft_repair`, `AUDIT 3` `e5e9b5e`):**
  - `DEV` (`discovery`): **{armB_donors["DEV"]}** donors
  - `VAL_DEV` (`validation`, SEALED): **{armB_donors["VAL_DEV"]}** donors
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
{rows_md}
"""
    PROTOCOL_MD.parent.mkdir(parents=True, exist_ok=True)
    PROTOCOL_MD.write_text(content, encoding="utf-8")
    print(f"Wrote {PROTOCOL_MD}")
    print(f"  Chroms: DEV={len(chroms['DEV'])}, VAL_DEV={len(chroms['VAL_DEV'])}, VAULT_FINAL={len(chroms['VAULT_FINAL'])}")
    print(f"  Arm A PCAWG donors: {dict(armA_donors)}")
    print(f"  Arm A HMF samples:  {dict(armA_hmf)}")
    print(f"  Arm B PCAWG donors: {dict(armB_donors)}")


if __name__ == "__main__":
    main()
