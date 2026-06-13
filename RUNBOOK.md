# RUNBOOK — driving the pipeline with `wgs.py`

`wgs.py` is a single-file CLI that runs the staged pipeline in `DESIGN.md`. Each stage writes a
new immutable file and is skipped on re-run once done (resume). Config is `config.toml`.

## Setup (one-time)
```
python3 -m venv .venv
.venv/bin/python -m pip install rich     # sole dependency (Homebrew python is PEP-668 managed)
```
Run everything as `.venv/bin/python wgs.py …` (or `source .venv/bin/activate` first).

## Pipeline shape
```
Keoni:  align → deepvariant → norm → vep → annotate → load → flag
J:      (DRAGEN VCF) ─────────────────→ norm → vep → annotate → load → flag
```
- **norm.vcf.gz** and **vep.vcf.gz** are durable checkpoints (VEP is the ~2 h expensive pass).
- **annotate** layers ClinVar `[+ gnomAD]` onto the VEP VCF (`bcftools annotate`) and writes
  **`annot/{key}.annotated.vcf.gz`** — the canonical, portable annotated VCF, with a provenance
  header (`##wgs_date / _reference / _vep / _clinvar / _gnomad / _bcftools`). Adding gnomAD later
  re-runs only `annotate`+`load`+`flag`, never VEP.
- **load** streams `bcftools +split-vep annotated.vcf.gz | ingest` → all variants land in
  **`report/variants.db`** (SQLite), one atomic transaction (no flattened TSV file).
- **flag** is a cheap SQL pass computing `in_bucket_a / in_bucket_b / panel / rule /
  priority_score` from `[filter]` + `[panels]`. "Filtering" = querying those flags.

## Commands
```
wgs status                         # every sample × stage: DONE / PENDING / BLOCKED(why) / size
wgs setup  [--yes] [--only ID] [--from ID] [--dry-run]   # installs + reference downloads
wgs run --sample KEY [--all | --from ID | --only ID] [--yes] [--dry-run] [--force]
wgs validate --sample Keoni.minimap2
wgs logs ID [--sample KEY]         # tail the latest per-stage logfile
```
Sample keys: `Keoni.minimap2`, `Keoni.bwa`, `Jonathan`, `Rachel`.
`run` prompts before each stage (`y`/`N`/`a`=all/`q`=quit); `--yes` skips prompts.
Long stages show a live panel: elapsed, output size + growth rate, last tool stderr line.
Full logs in `logs/<sample>.<stage>.<ts>.log`; success markers in `logs/meta/`.

## Querying the agent DB
```
sqlite3 report/variants.db "SELECT * FROM variants WHERE sample='Jonathan' AND in_bucket_a"
sqlite3 report/variants.db "SELECT * FROM variants WHERE gnomADg_AF < 1e-4 AND panel='longevity'"
```
One `variants` table, all samples (column `sample`), all annotated variants. Agents read rows and
write back `research_summary` / `confidence` / `sources`. **Re-running `load` preserves those and
the flag columns** (upsert refreshes annotation columns only).

## Current state (2026-06-01)
- ✅ ref FASTA, ClinVar (chr-prefixed + normalized), **VEP 115 built from source**.
- ⏳ VEP cache (~25 GB) downloading over Ensembl FTP (~3 MB/s).
- ✅ Jonathan `norm` (1.56M variants). ⚠️ **Rachel's VCF is corrupt — re-sync needed.**
- gnomAD deferred: `[reference].use_gnomad = false`. Layer it in later (see below) with no rework.

## Recommended next steps
1. When the cache finishes: `wgs run --sample Jonathan` → `report/variants.db` with ClinVar
   buckets. (Keoni needs R2 synced + align/call first; R2 was still syncing.)
2. Re-sync Rachel's VCF, then `wgs run --sample Rachel`.
3. `wgs validate --sample Keoni.minimap2` against the oracle (stub — implement xlsx rsID join).

## Adding gnomAD later (no re-run of VEP)
gnomAD v4.1 full is **~185 GB exomes + ~524 GB genomes** — needs external storage (won't fit the
internal disk). Plan: put the DBs on an external SSD, point `[reference].gnomad_name` at it, build
the `gnomad` setup stage to download + **normalize** + rename `INFO/AF→gnomADg_AF`, set
`use_gnomad = true`, then `wgs run --sample KEY --only load --force` + `--only flag`. VEP is never
re-run — `load` just adds the gnomAD `bcftools annotate` segment to its pipe.

## Open config items
- **`[reference].gnomad_url`** empty + `use_gnomad=false` — fill when storage is sorted.
- **`[deepvariant].brew_tap`** — confirm the exact tap in the Lambda-Biolab README (Keoni align/call).
- **`validate`** is a stub — implement the xlsx rsID intersection against `variants`.

## Notes
- **Disk:** per-stage free-space preflight (need + 10 GB margin). The bwa accuracy run adds a
  second CRAM — delete the minimap2 CRAM after smoke-validation if tight.
- **DeepVariant:** `make_examples` is interrupt-unsafe — the runner wipes `work/dv_<key>/` before a
  (re)run; postprocess pinned to `--cpus 1` via `[compute].dv_postprocess_cpus`.
- **VEP install** (Apple Silicon, encoded in the `vep_software` setup stage): not brew/bioconda —
  git-clone + `INSTALL.pl` with `C_INCLUDE_PATH=/opt/homebrew/include` (lzma), then
  `install_name_tool` re-points the HTS/Faidx bundles at the arm64 htslib; invoke by absolute path.
- **Panels/thresholds** live in `config.toml` (`[filter]`, `[panels]`) — edit and
  `wgs run --sample KEY --only flag --force` to re-flag instantly (no re-annotation).
