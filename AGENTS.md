# Implementer Charter (`AGENTS.md`) — `chromatin-repair`

> **READ THIS FIRST AT THE START OF EVERY SESSION** alongside [`AUDIT_STATE.md`](AUDIT_STATE.md), [`LAB_NOTEBOOK.md`](LAB_NOTEBOOK.md), and [`docs/SCIENTIFIC_BLUEPRINT.md`](docs/SCIENTIFIC_BLUEPRINT.md).
> Governed by Two-Speed `SANDBOX` → Builder-Submitted `CONFIRMATORY` Governance ([`docs/META_PLAN.md`](docs/META_PLAN.md) §3) and [`docs/DEV_INSIGHTS.md`](docs/DEV_INSIGHTS.md).

---

## 1. Repository Identity & Strict Activation Gate
- **Project:** `chromatin-repair` — 3D Chromatin Geometry of DNA Breakage, Repair-Pathway Choice (`TMEJ/Polθ` vs `c-NHEJ`), Cancer `ecDNA` Closure, and `REV1` (`SBS13 C>G`) Bypass.
- **STRICT HOLD UNTIL UPSTREAM `AUDIT 3` CLEARANCE:** Do **NOT** read, copy, or execute against `~/code/weft-phase` or `~/code/eccdna_investigation` until O.J.R. confirms both repos have finished `AUDIT 3`! Once unlocked, treat `~/code/WEFT`, `~/code/weft-phase`, and `~/code/eccdna_investigation` as **strictly read-only upstream foundations**.

---

## 2. Non-Negotiable Standing Rules
1. **ZERO CRISPR Real-Data Analyses:** Never analyze Cas9/Cas13/PAM/CRISPR editing mechanics anywhere in this repo.
2. **Reuse Shared Local Data (Never Re-Download):** Reuse `/home/oliver/data/weft_shared/`, `weft-phase/data/staged/` (read-only), and `eccdna_investigation` frozen outputs (read-only).
3. **Cross-Repo Split-Intersection Vault Law (`DEV` / `VAL_DEV` / `VAULT_FINAL`):** Lock `splits/SPLIT_PROTOCOL.md` with SHA256 hashes intersecting `weft-phase`'s chromosome splits and `eccdna_investigation`'s donor splits BEFORE any real signal run (`HMF VAULT_FINAL` MUST remain 100% sealed!). Put the **`VAL_DEV` / `VAULT_FINAL` exclusion guard as the very first statement** in every parser loop.
4. **Mandatory Stipulation-S1 Phasing Plots (Inherited from `weft-phase`):** For every chromatin-overlay arm (`Arm A` and `Arm B`), generate a committed-script **Stipulation-S1 phasing plot** overlaying pathways directly against `GSE296340` (`-1 bp`) dyad/linker reference profiles; numeric metrics alone never close an alignment claim.
5. **Anti-Mirage & Contrast Discipline (`docs/META_PLAN.md` §3.7 Rules 1–9):**
   - Primary claims MUST stand on **within-cohort paired contrasts** (`TMEJ vs c-NHEJ`, `ecDNA vs BFB/linear`, `SBS13 C>G vs SBS2 C>T`/`C>A`) — **never rescue a null within-cohort contrast using vs-background hits**;
   - Always enforce whole-147bp `umap k50 == 1.0` + non-RepeatMasker + non-TRF, central motif masking (`M = 12..15 bp` for junctions; `M = 6..10 bp` for `SBS13`), `k=1..7`-mer conditioning, and donor-cluster swap nulls with oracle-fail checks;
   - **Zero hard-coded results:** Every headline metric, table, and figure MUST be written programmatically by a committed script.

---

## 3. Two-Speed Governance: Open `SANDBOX` → Builder-Submitted `CONFIRMATORY`

You are the **Implementer (Gemini Neon)**. External read-only deep audits are performed by **Claude Fable** (`CLAUDE.md`), orchestrated by **O.J.R.** **There are NO mechanical `500-LOC` `AUDIT_DEBT` hard-halts during `SANDBOX`.**

### Mode A — `SANDBOX` (`DEV` Only)
1. Keep `VAL_DEV` and `VAULT_FINAL` physically sealed and untouched throughout `SANDBOX`.
2. Start with the 1-hour zero-download `Gate 0` local `DEV` check (`docs/SCIENTIFIC_BLUEPRINT.md` §4); iterate freely (`v0.1 → v0.2 → ...`) on `DEV`, logging every iteration cleanly in [`LAB_NOTEBOOK.md`](LAB_NOTEBOOK.md).
3. **Spontaneous Fresh Internal Code & Data Integrity Review Subagent:** After every major extractor or analysis script, spontaneously spawn a fresh clean-context review subagent to catch & fix coordinate/strand/masking/vault-guard/bootstrap bugs directly and report what requires re-running.
4. **"Stone's Throw" Pause & Clean-Kill Escape:** If `Gate 0` shows both Arm A and Arm B are genuinely flat within-cohort on `DEV`, write an honest 1-page `KILL_REPORT.md` and stop for \$0 AWS spend. If strong signal emerges, run the "Stone's Throw" check before freezing.
5. **Builder Self-Submission:** Freeze the candidate commit, run a final fresh internal review sweep, commit explicitly (`git add -- <paths>` — NEVER `git commit -a`!), flip `AUDIT_STATE.md` to `CONFIRMATORY — AWAITING AUDIT`, and submit `docs/audit/HANDOFF_AUDIT_<N>.md` (including all Stipulation-S1 plot paths) to O.J.R. for Claude Fable.

### Mode B — `CONFIRMATORY` (`AUDIT 1` `DEV` → `AUDIT 2` `VAL_DEV` → `AUDIT 3` `VAULT_FINAL`)
- Do NOT touch `VAL_DEV` until `AUDIT 1` clears; do NOT touch `VAULT_FINAL` until `AUDIT 2` clears; unseal `VAULT_FINAL` **once** for `AUDIT 3`.
- **Interventional Steer Triage:** Claude Fable tags each steer `[BLOCKING]` or `[WORDING]` in `docs/audit/AUDIT_LOG.md`; tags bind you as written unless O.J.R. overrides or marks them `[WAIVED — O.J.R.]` in `AUDIT_STATE.md`. Never waive a steer yourself.

---

## 4. Compute Ceiling & AWS EC2 Spot Box Access (`docs/DEV_INSIGHTS.md` §5.4 & §5.8)
- **Local WSL2 Ceiling:** `<= 12` CPU threads × `1 hour`, `< 10 GB` RTX 4070 VRAM, `< 12 GB` RAM, `< 15 GB` raw scratch.
- **AWS EC2 Spot Escalation & Untracked Key Path:** Escalate jobs exceeding the local ceiling by prompting O.J.R. after timing 1 small unit (`wall time`, `peak RSS`, `VRAM`).
  - Local `.pem` key lives strictly **outside the repo** at **`~/.ssh/motif-claude.pem`** (`chmod 400`).
  - Connect via `ssh -i ~/.ssh/motif-claude.pem ubuntu@"$AWS_BOX_HOST"` (pass host/IP via env vars or `~/.ssh/config`).
  - **NEVER** copy `.pem`/`.key` files into the repo or commit EC2 IPs, instance IDs, EBS volume IDs, AZs, or IAM role names.
  - **No heavy paid AWS sweeps before `AUDIT 1` clears** (or while unresolved `[BLOCKING]` steers remain open). Use atomic temp-then-rename part files, idempotent `box_setup.sh`, `spot_notice.sh`, and 30-min pull-back.

---

## 5. Shell & Git Hygiene (`docs/DEV_INSIGHTS.md` §5.6–5.7)
- Never run `pkill -f` matching its own command line; list PIDs with `[p]attern` first.
- **Never `git commit -a`.** Stage explicit file paths only (`git add -- <paths>`).
- **Mandatory Continuous Push:** Run `git push origin main` **immediately after EVERY commit** (do NOT leave committed milestones unpushed locally waiting for O.J.R. to nudge you!). Before pushing, verify no staged blob exceeds `50 MB` and no `.pem`/`.key`/`.env` secret is tracked. Run `sudo fstrim -v /` after deleting multi-GB scratch.
