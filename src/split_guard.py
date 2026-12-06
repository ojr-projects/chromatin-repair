"""Cross-repo split-intersection vault guard for chromatin-repair.

Enforces BOTH orthogonal holdout axes simultaneously:
  1. Chromosome axis (inherited from weft-phase/splits/human_chrom_splits.tsv)
  2. Donor / sample axis:
     - Arm A PCAWG donors & aliquots (eccdna_investigation/splits/pcawg_{donor,aliquot}_splits.tsv)
     - Arm A HMF amplicon samples (eccdna_investigation/splits/hmf_amplicon_splits.tsv)
     - Arm B PCAWG donors (WEFT/benchmarks/splits/pcawg_donor_split_v1.tsv: discovery/validation)

VAL_DEV and VAULT_FINAL remain strictly sealed throughout SANDBOX unless explicitly unlocked
with allow_sealed_vault=True after the corresponding AUDIT gate clears.
"""

from __future__ import annotations

import csv
import hashlib
import re
from dataclasses import dataclass
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
PROTOCOL_MD = REPO_ROOT / "splits" / "SPLIT_PROTOCOL.md"

WEFT_PHASE_CHROM_SPLITS = Path("/home/oliver/code/weft-phase/splits/human_chrom_splits.tsv")
ECC_PCAWG_DONOR_SPLITS = Path("/home/oliver/code/eccdna_investigation/splits/pcawg_donor_splits.tsv")
ECC_PCAWG_ALIQUOT_SPLITS = Path("/home/oliver/code/eccdna_investigation/splits/pcawg_aliquot_splits.tsv")
ECC_HMF_SPLITS = Path("/home/oliver/code/eccdna_investigation/splits/hmf_amplicon_splits.tsv")
WEFT_PCAWG_DONOR_SPLITS = Path("/home/oliver/code/WEFT/benchmarks/splits/pcawg_donor_split_v1.tsv")

SEALED_SPLITS: frozenset[str] = frozenset({"VAL_DEV", "VAULT_FINAL"})

CHROM_SPLITS: dict[str, frozenset[str]] = {
    "DEV": frozenset({"chr1", "chr3", "chr5", "chr7", "chr9", "chr11", "chr13", "chr15", "chr17", "chr19", "chr22"}),
    "VAL_DEV": frozenset({"chr4", "chr6", "chr12", "chr14", "chr18", "chr21"}),
    "VAULT_FINAL": frozenset({"chr2", "chr8", "chr10", "chr16", "chr20"}),
}

ARMB_SPLIT_MAP: dict[str, str] = {
    "discovery": "DEV",
    "validation": "VAL_DEV",
}


def normalize_chrom(chrom: str) -> str:
    """Normalize chromosome name to UCSC 'chr*' form."""
    c = chrom.strip()
    if c.startswith("chr"):
        return c
    if c == "MT":
        return "chrM"
    return f"chr{c}"


def sha256_file(path: Path) -> str:
    """Compute SHA256 hex digest of a file."""
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _parse_protocol_hashes(protocol_path: Path) -> dict[str, str]:
    text = protocol_path.read_text(encoding="utf-8")
    out: dict[str, str] = {}
    for m in re.finditer(r"^\|\s*`([^`]+)`\s*\|\s*`([0-9a-f]{64})`\s*\|$", text, flags=re.M):
        out[m.group(1)] = m.group(2)
    return out


def assert_not_sealed(split_name: str, allow_sealed_vault: bool = False) -> None:
    """Raise PermissionError if a sealed split is requested without explicit authorization."""
    if split_name in SEALED_SPLITS and not allow_sealed_vault:
        raise PermissionError(
            f"Refusing to open sealed split '{split_name}' without explicit allow_sealed_vault=True."
        )


@dataclass(frozen=True)
class ChromatinRepairSplitGuard:
    """Dual-axis (chromosome x donor/sample) split exclusion guard."""

    allowed_splits: frozenset[str]
    allowed_chroms: frozenset[str]
    chrom_to_split: dict[str, str]
    armA_pcawg_donors: frozenset[str]
    armA_pcawg_aliquots: frozenset[str]
    armA_pcawg_donor_to_split: dict[str, str]
    armA_pcawg_aliquot_to_donor: dict[str, str]
    armA_hmf_samples: frozenset[str]
    armA_hmf_sample_to_split: dict[str, str]
    armB_pcawg_donors: frozenset[str]
    armB_pcawg_aliquots: frozenset[str]
    armB_pcawg_donor_to_split: dict[str, str]
    armB_pcawg_aliquot_to_donor: dict[str, str]

    def allow_chrom(self, chrom: str) -> bool:
        return normalize_chrom(chrom) in self.allowed_chroms

    def allow_junction_chroms(self, c1: str, c2: str) -> bool:
        """Require BOTH breakends of a junction/SV to lie in allowed chromosomes."""
        return (normalize_chrom(c1) in self.allowed_chroms) and (normalize_chrom(c2) in self.allowed_chroms)

    def allow_armA_pcawg_donor(self, donor_id: str) -> bool:
        return donor_id in self.armA_pcawg_donors

    def allow_armA_pcawg_aliquot(self, aliquot_id: str) -> bool:
        return aliquot_id in self.armA_pcawg_aliquots

    def allow_armA_hmf_sample(self, sample_name: str) -> bool:
        return sample_name in self.armA_hmf_samples

    def allow_armB_pcawg_donor(self, donor_id: str) -> bool:
        return donor_id in self.armB_pcawg_donors

    def allow_armB_pcawg_aliquot(self, aliquot_id: str) -> bool:
        return aliquot_id in self.armB_pcawg_aliquots


def load_split_guard(
    allowed_splits: tuple[str, ...] = ("DEV",),
    *,
    allow_sealed_vault: bool = False,
    verify_sha256: bool = True,
) -> ChromatinRepairSplitGuard:
    """Load and verify the cross-repo split-intersection guard."""
    allowed = frozenset(allowed_splits)
    if not allowed:
        raise ValueError("allowed_splits must be non-empty")
    for sp in sorted(allowed):
        assert_not_sealed(sp, allow_sealed_vault=allow_sealed_vault)
        if sp not in CHROM_SPLITS:
            raise ValueError(f"Unknown split '{sp}'")

    if verify_sha256:
        if not PROTOCOL_MD.exists():
            raise FileNotFoundError(f"Missing {PROTOCOL_MD}; run scripts/build_splits.py first.")
        expected = _parse_protocol_hashes(PROTOCOL_MD)
        checked_paths = {
            "weft-phase/splits/human_chrom_splits.tsv": WEFT_PHASE_CHROM_SPLITS,
            "eccdna_investigation/splits/pcawg_donor_splits.tsv": ECC_PCAWG_DONOR_SPLITS,
            "eccdna_investigation/splits/pcawg_aliquot_splits.tsv": ECC_PCAWG_ALIQUOT_SPLITS,
            "eccdna_investigation/splits/hmf_amplicon_splits.tsv": ECC_HMF_SPLITS,
            "WEFT/benchmarks/splits/pcawg_donor_split_v1.tsv": WEFT_PCAWG_DONOR_SPLITS,
            "src/split_guard.py": Path(__file__).resolve(),
        }
        for key, fp in checked_paths.items():
            if key not in expected:
                raise RuntimeError(f"Missing SHA256 ledger entry for {key} in {PROTOCOL_MD}")
            actual = sha256_file(fp)
            if actual != expected[key]:
                raise RuntimeError(f"SHA256 mismatch for {key}: expected {expected[key]}, got {actual}")

    # 1. Chromosome split (verify against upstream human_chrom_splits.tsv)
    chrom_to_split: dict[str, str] = {}
    with WEFT_PHASE_CHROM_SPLITS.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            ch = normalize_chrom(row["chrom"])
            sp = row["split"].strip()
            chrom_to_split[ch] = sp
    allowed_chroms = frozenset(ch for ch, sp in chrom_to_split.items() if sp in allowed)

    # 2. Arm A PCAWG donor & aliquot splits
    armA_d_split: dict[str, str] = {}
    armA_donors: set[str] = set()
    with ECC_PCAWG_DONOR_SPLITS.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            did = row["icgc_donor_id"].strip()
            sp = row["split"].strip()
            armA_d_split[did] = sp
            if sp in allowed:
                armA_donors.add(did)

    armA_a_to_d: dict[str, str] = {}
    armA_aliquots: set[str] = set()
    with ECC_PCAWG_ALIQUOT_SPLITS.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            aid = row["aliquot_id"].strip()
            did = row["icgc_donor_id"].strip()
            sp = row["split"].strip()
            armA_a_to_d[aid] = did
            if sp in allowed:
                armA_aliquots.add(aid)

    # 3. Arm A HMF amplicon sample splits
    armA_hmf_split: dict[str, str] = {}
    armA_hmf: set[str] = set()
    with ECC_HMF_SPLITS.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            sn = row["sample_name"].strip()
            sp = row["split"].strip()
            armA_hmf_split[sn] = sp
            if sp in allowed:
                armA_hmf.add(sn)

    # 4. Arm B PCAWG donor & aliquot splits (WEFT / 03_weft_repair)
    armB_d_split: dict[str, str] = {}
    armB_donors: set[str] = set()
    armB_a_to_d: dict[str, str] = {}
    armB_aliquots: set[str] = set()
    with WEFT_PCAWG_DONOR_SPLITS.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            did = row["icgc_donor_id"].strip()
            raw_sp = row["split"].strip()
            sp = ARMB_SPLIT_MAP.get(raw_sp)
            if sp is None:
                raise RuntimeError(f"Unexpected split '{raw_sp}' in {WEFT_PCAWG_DONOR_SPLITS}")
            armB_d_split[did] = sp
            aliquots = [a.strip() for a in row["aliquot_ids"].split(",") if a.strip()]
            for aid in aliquots:
                armB_a_to_d[aid] = did
            if sp in allowed:
                armB_donors.add(did)
                armB_aliquots.update(aliquots)

    return ChromatinRepairSplitGuard(
        allowed_splits=allowed,
        allowed_chroms=allowed_chroms,
        chrom_to_split=chrom_to_split,
        armA_pcawg_donors=frozenset(armA_donors),
        armA_pcawg_aliquots=frozenset(armA_aliquots),
        armA_pcawg_donor_to_split=armA_d_split,
        armA_pcawg_aliquot_to_donor=armA_a_to_d,
        armA_hmf_samples=frozenset(armA_hmf),
        armA_hmf_sample_to_split=armA_hmf_split,
        armB_pcawg_donors=frozenset(armB_donors),
        armB_pcawg_aliquots=frozenset(armB_aliquots),
        armB_pcawg_donor_to_split=armB_d_split,
        armB_pcawg_aliquot_to_donor=armB_a_to_d,
    )
