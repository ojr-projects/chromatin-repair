"""Unit tests for ChromatinRepairSplitGuard (cross-repo dual-axis vault seals)."""

from __future__ import annotations

import csv
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from src.split_guard import (
    CHROM_SPLITS,
    ECC_HMF_SPLITS,
    ECC_PCAWG_DONOR_SPLITS,
    WEFT_PCAWG_DONOR_SPLITS,
    load_split_guard,
)


def main() -> None:
    # 1. Default DEV guard loads and verifies all SHA256s
    guard = load_split_guard(("DEV",), verify_sha256=True)

    # 2. Chromosome checks (DEV accepted; VAL_DEV, VAULT_FINAL, sex/MT rejected)
    for c in CHROM_SPLITS["DEV"]:
        assert guard.allow_chrom(c), f"DEV chrom {c} rejected"
        assert guard.allow_chrom(c.removeprefix("chr")), f"Unprefixed DEV chrom {c} rejected"
    for sp in ("VAL_DEV", "VAULT_FINAL"):
        for c in CHROM_SPLITS[sp]:
            assert not guard.allow_chrom(c), f"Sealed {sp} chrom {c} leaked!"
    for non_auto in ("chrX", "chrY", "chrM", "MT", "X"):
        assert not guard.allow_chrom(non_auto), f"Non-autosome {non_auto} allowed!"

    # 3. Mixed-vault junction guard
    assert guard.allow_junction_chroms("chr1", "chr3")
    assert not guard.allow_junction_chroms("chr1", "chr2")
    assert not guard.allow_junction_chroms("chr4", "chr1")
    assert not guard.allow_junction_chroms("chr8", "chr10")

    # 4. Arm A PCAWG donor splits
    n_a_dev = n_a_sealed = 0
    with ECC_PCAWG_DONOR_SPLITS.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            did, sp = row["icgc_donor_id"].strip(), row["split"].strip()
            if sp == "DEV":
                assert guard.allow_armA_pcawg_donor(did)
                n_a_dev += 1
            else:
                assert not guard.allow_armA_pcawg_donor(did), f"Arm A PCAWG {sp} donor {did} leaked!"
                n_a_sealed += 1
    assert n_a_dev > 0 and n_a_sealed > 0

    # 5. Arm A HMF sample splits
    n_hmf_dev = n_hmf_sealed = 0
    with ECC_HMF_SPLITS.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            sn, sp = row["sample_name"].strip(), row["split"].strip()
            if sp == "DEV":
                assert guard.allow_armA_hmf_sample(sn)
                n_hmf_dev += 1
            else:
                assert not guard.allow_armA_hmf_sample(sn), f"Arm A HMF {sp} sample {sn} leaked!"
                n_hmf_sealed += 1
    assert n_hmf_dev == 1314 and n_hmf_sealed == 878

    # 6. Arm B PCAWG donor splits
    n_b_dev = n_b_val = 0
    with WEFT_PCAWG_DONOR_SPLITS.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            did, sp = row["icgc_donor_id"].strip(), row["split"].strip()
            if sp == "discovery":
                assert guard.allow_armB_pcawg_donor(did)
                n_b_dev += 1
            else:
                assert not guard.allow_armB_pcawg_donor(did), f"Arm B PCAWG {sp} donor {did} leaked!"
                n_b_val += 1
    assert n_b_dev > 0 and n_b_val > 0

    # 7. Refusal tests for VAL_DEV and VAULT_FINAL
    for sealed in ("VAL_DEV", "VAULT_FINAL"):
        raised = False
        try:
            load_split_guard((sealed,))
        except PermissionError:
            raised = True
        assert raised, f"load_split_guard(({sealed!r},)) did NOT raise PermissionError!"

    print(
        f"ALL SPLIT GUARD TESTS PASSED: "
        f"chrom_DEV={len(guard.allowed_chroms)}, "
        f"armA_PCAWG_DEV={n_a_dev} (sealed={n_a_sealed}), "
        f"armA_HMF_DEV={n_hmf_dev} (sealed={n_hmf_sealed}), "
        f"armB_PCAWG_DEV={n_b_dev} (sealed={n_b_val}), "
        f"VAL_DEV/VAULT_FINAL PermissionError=OK"
    )


if __name__ == "__main__":
    main()
