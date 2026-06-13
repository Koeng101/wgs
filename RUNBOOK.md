# RUNBOOK — driving the pipeline with `wgs.py`

`wgs.py` is a single-file CLI that runs the staged pipeline in `DESIGN.md`. Each stage writes a
new immutable file and is skipped on re-run once done (resume). Config is `config.toml`.
Reference databases live on an external drive prepared by `download.sh`; `wgs` reads them in
place (`--db PATH`) and copies nothing locally.

## Setup (one-time)
```
python3 -m venv .venv
.venv/bin/python -m pip install rich     # sole dependency (Homebrew python is PEP-668 managed)
```
`rich` is optional — without it the CLI degrades to plain text. Run everything as
`.venv/bin/python wgs.py …` (or `source .venv/bin/activate` first).

## Pipeline shape
```
Keoni:  align → deepvariant → annotate
J / R:  (DRAGEN VCF) ─────────→ annotate          # enter at annotate, via raw_vcf
```
- **`align`** → `align/{key}.markdup.cram` — minimap2 (smoke) or bwa (accuracy), sort + markdup.
- **`deepvariant`** → `vcf/{key}.dv.vcf.gz` (+ gVCF) — Metal build, `--model_type=WGS`.
- **`annotate`** → `annot/{key}.annotated.vcf.gz` — one stage, two internal steps:
  1. `bcftools norm -m -any` | **VEP** (cache + ClinVar via `--custom`) → temp VEP VCF (~2 h).
  2. **gnomAD overlay**: per-chromosome `bcftools annotate` pulling all ~240 gnomAD fields
     (`gnomADg_*`) → the final VCF. With `use_gnomad = false` the VEP temp is the output
     (ClinVar-only, e.g. drive unplugged).

The annotated VCF is the deliverable — no filtering, no database, no flattened table (see
DESIGN §7). A downstream agent layer reads it directly (e.g. `bcftools +split-vep`).

## Commands
```
wgs                                # no args → prints help
wgs --help                         # full help with examples
wgs status [--sample KEY]          # every sample × stage: DONE / PENDING / BLOCKED(why) / size
wgs db                             # is the reference drive mounted & complete? present/size table
wgs run --sample KEY [--only ID | --from ID] [--yes] [--dry-run] [--force]
wgs setup [--yes] [--only ID] [--from ID] [--dry-run]   # host tools — macOS/Homebrew only
wgs logs ID [--sample KEY]         # tail the latest per-stage logfile
wgs --db /Volumes/OtherDrive/db run --sample KEY        # point at a different DB drive
```
Sample keys: `Keoni.minimap2`, `Keoni.bwa`, `Jonathan`, `Rachel`. Stage IDs: `align`,
`deepvariant`, `annotate` (and setup: `brew_bwa`, `vep_software`, `brew_dv`).

`run` prompts before each stage (`y`/`N`/`a`=all/`q`=quit); `--yes` skips prompts. `--force`
redoes a DONE stage, archiving the old output to `.bak-<ts>`. `--dry-run` prints the exact
commands and runs nothing. Long stages show a live panel: elapsed, output size + growth rate,
last tool stderr line. Full logs in `logs/<sample>.<stage>.<ts>.log`; success markers in
`logs/meta/`.

## Reading the annotated VCF
```
# pull a flat table of the columns an agent cares about
bcftools +split-vep annot/Jonathan.annotated.vcf.gz \
  -f '%CHROM\t%POS\t%REF\t%ALT\t%SYMBOL\t%Consequence\t%HGVSp\t%Existing_variation\t%CLNSIG[\t%GT\t%DP]\n' -d

# rare + ClinVar-flagged, as an ad-hoc slice
bcftools view -i 'INFO/gnomADg_AF<1e-4' annot/Jonathan.annotated.vcf.gz | bcftools +split-vep -f '...' -d
```
ClinVar fields (`CLNSIG`/`CLNREVSTAT`/`CLNDN`/`ALLELEID`) live in the VEP CSQ; gnomAD fields are
INFO keys prefixed `gnomADg_`.

## Current state
- ✅ End-to-end proven: Keoni's full annotated VCF built (7.8 GB, ~5.98M variants, all 240
  gnomAD fields + 4 ClinVar CSQ fields; APOE het 0/1 DP=48 AF≈15.7%).
- ✅ Drive `/Volumes/Untitled/db` provisioned: reference (+faidx+mmi), VEP 115 cache, ClinVar
  (chr-renamed + normalized), gnomAD v4.1 genomes (24 per-chrom files). `wgs db` confirms.
- ⬜ bwa index not built (optional — needed only for `Keoni.bwa`): `download.sh bwa-index`.
- ⚠️ Rachel's DRAGEN VCF was corrupt on an earlier sync — re-verify before `wgs run --sample Rachel`.

## Recommended next steps
1. `wgs run --sample Jonathan` → `annot/Jonathan.annotated.vcf.gz` (annotate-only, ~2–3 h).
2. Re-sync/verify Rachel's VCF, then `wgs run --sample Rachel`.
3. For the accuracy-grade Keoni: `download.sh bwa-index`, then `wgs run --sample Keoni.bwa`.
4. Validate against the oracle: intersect `keoni_annotated.xlsx` rsIDs with the annotated VCF
   (DESIGN §11).

## Notes
- **Drive:** if `wgs db` shows ✗ / "not mounted", plug the drive in or pass `--db PATH`. The
  default root is `config.toml` `[db].root`. Provision a fresh drive with `download.sh all`
  (gnomAD makes that a multi-day run; do `reference`/`vep`/`clinvar` first).
- **Disk:** per-stage free-space preflight (need + 10 GB margin). The bwa accuracy run adds a
  second CRAM — delete the minimap2 CRAM after smoke-validation if tight.
- **DeepVariant:** `make_examples` is interrupt-unsafe — the runner wipes `work/dv_<key>/` before
  a (re)run; postprocess pinned to `--cpus 1` via `[compute].dv_postprocess_cpus` (mandatory —
  the Metal build segfaults otherwise).
- **VEP install** (Apple Silicon, encoded in the `vep_software` setup stage): not brew/bioconda —
  git-clone + `INSTALL.pl` with `C_INCLUDE_PATH=/opt/homebrew/include` (lzma), then
  `install_name_tool` re-points the HTS/Faidx bundles at the arm64 htslib; invoked by absolute
  path (system Perl is hardened).
- **Setup stages are macOS-only** (Homebrew + the Apple-Silicon VEP/DeepVariant builds). On
  Linux, install bwa / samtools / bcftools / VEP / DeepVariant however you like; the pipeline
  stages themselves are platform-agnostic.
- **gnomAD toggle:** `[reference].use_gnomad = false` annotates ClinVar-only (skips the overlay) —
  useful when the drive is detached. Set it back to `true` and re-run `--only annotate --force`
  to layer gnomAD back in.
