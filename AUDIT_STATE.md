# Audit State & Mode Ledger (`AUDIT_STATE.md`) — `chromatin-repair`

> **Governance Mode:** Two-Speed `SANDBOX` → Builder-Submitted `CONFIRMATORY` (`AGENTS.md` §3 — Zero Mechanical `500-LOC` `AUDIT_DEBT` Halts).
> **Last Updated:** 2026-12-06 (**CLEAN FAST-KILL AT `Gate 0` (`DEV` ONLY — \$0 AWS SPEND)**: both Arm A and Arm B flat within-cohort on `DEV`; documented in [`KILL_REPORT.md`](KILL_REPORT.md) with `VAL_DEV` & `VAULT_FINAL` 100% sealed.)

---

## Current Status
- **Project:** `chromatin-repair` — 3D Chromatin Geometry of DNA Breakage, Repair-Pathway Choice (`TMEJ/Polθ` vs `c-NHEJ`), Cancer `ecDNA` Closure, and `REV1` (`SBS13 C>G`) Bypass
- **Active Governance Mode:** **`CLOSED — CLEAN FAST-KILL AT Gate 0 (DEV ONLY, $0 AWS)`**
- **Current Version:** `v0.1` (`Gate 0` Clean Fast-Kill Archive; see [`KILL_REPORT.md`](KILL_REPORT.md))
- **Held-Out Vaults:** **`VAL_DEV` = SEALED (UNTOUCHED, `val_dev_chroms_seen == 0`)** | **`VAULT_FINAL` = SEALED (UNTOUCHED, `vault_final_chroms_seen == 0`)** *(Cross-repo split-intersection manifest locked in `splits/SPLIT_PROTOCOL.md`.)*
- **Compute Target:** Local WSL2 (`< 10 min` total, \$0 AWS spend).
- **Open Claude Fable Steers:** `NONE`

---

## Upstream Unlock Gate

| Upstream Dependency | Required Condition | Status |
|---|---|---|
| **`eccdna_investigation` (`juncmech v0.5.4` + `v0.6.1`)** | `AUDIT 3` Cleared + closeout complete | **`AUDIT 3 CLEARED` (`c966359`) + `v0.6.1` Option B (`340c413`)** |
| **`weft-phase` (`WEFT-Phase-MC`)** | `AUDIT 3` (`VAULT_FINAL`) Cleared | **`AUDIT 3 ACCEPTED` (`eb6ae29`, Pass 13)** |
| **`03_weft_repair` (`WEFT-Repair`)** | `AUDIT 3` (`VAULT_FINAL`) Cleared | **`AUDIT 3 GO` (`e5e9b5e`, `weft-hillclimb/docs/audit/AUDIT_LOG.md`)** |

---

## Scientific Gate & Confirmatory Audit Progress

| Milestone | Scope (`docs/SCIENTIFIC_BLUEPRINT.md`) | Status | Commit | Handoff / Artifact |
|---|---|---|---|---|
| **`Gate 0` (`SANDBOX` `DEV`)** | 1-Hour Zero-Download Local `DEV` Smoke: Arm A (`TMEJ` vs `c-NHEJ` & `ecDNA` vs `BFB`/linear) + Arm B (`SBS13 C>G` vs `C>A` vs `SBS2 C>T`) + Stipulation-S1 plots | **`KILLED (FLAT WITHIN-COHORT ON DEV)`** | *pending* | [`KILL_REPORT.md`](KILL_REPORT.md), [`LAB_NOTEBOOK.md`](LAB_NOTEBOOK.md) |
| **`AUDIT 1` (`CONFIRMATORY`)** | Builder self-submitted frozen `DEV` candidate deep audit by Claude Fable | `LOCKED` | — | — |
| **`AUDIT 2` (`CONFIRMATORY`)** | Frozen `VAL_DEV` replication verification | `LOCKED` | — | — |
| **`AUDIT 3` (`CONFIRMATORY`)** | Single-shot `VAULT_FINAL` confirmation + Sense & Equation audit | `LOCKED` | — | — |

---

## Active & Historical Steer Triage
| Steer # | Pass | Triage Tag | Summary | Status | Verified Commit |
|---:|---:|---|---|---|---|
| — | — | — | *No confirmatory audits submitted yet.* | — | — |
