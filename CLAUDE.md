# WGS interpretation pipeline — read me first

A local, accuracy-first pipeline that turns whole-genome data into an **agent-ready annotated
VCF**: align → call → annotate, every variant cross-referenced against VEP, ClinVar, and full
gnomAD v4.1. Compute runs locally on the **M1 Max Mac Studio (32 GB)**.

The driver is **`wgs.py`** (one file). Full design is in **`DESIGN.md`**; the command reference
is in **`RUNBOOK.md`**. This file is the orientation.

## Shape
```
Keoni:  align → deepvariant → annotate        # full pipeline (test case)
J / R:  (DRAGEN VCF) ─────────→ annotate       # annotate-only, enter via raw_vcf
```
Deliverable: `annot/{key}.annotated.vcf.gz`. No filtering, no database — the VCF is the interface
(see `DESIGN.md` §7). Reference DBs live on an **external drive** prepared by `download.sh`;
`wgs` reads them in place (`--db PATH`) and copies nothing.

## State of play
- **Proven end-to-end.** Keoni's full annotated VCF was built (7.8 GB, ~5.98M variants, all 240
  gnomAD fields + ClinVar in CSQ; APOE het 0/1 DP=48 AF≈15.7%).
- Drive `/Volumes/Untitled/db` is provisioned (reference+faidx+mmi, VEP 115 cache, normalized
  ClinVar, gnomAD v4.1 genomes). `wgs db` confirms what's present.
- Host tools installed on this Mac: VEP (built from source) ✅, DeepVariant Metal build ✅,
  samtools/bcftools/minimap2 ✅. bwa index **not** built (optional — only `Keoni.bwa` needs it).
- ⚠️ Rachel's DRAGEN VCF was corrupt on an earlier sync — re-verify before running her.

## Data in this folder (gitignored — code + docs are tracked, data is not)
- `fq/` — Keoni's 30x WGS paired FASTQs (the test case).
- `vcf/JonathanWallis.vcf.gz`, `vcf/RachelWallis.vcf.gz` — DRAGEN VCFs (annotate-only entry).
- `keoni_annotated.xlsx` — the Sequencing.com report we reproduce = **validation oracle** (tracked).
- `align/ vcf/ annot/ work/ logs/` — pipeline outputs/intermediates (regenerable).

## Decisions locked in
- **Caller:** DeepVariant 1.9 macOS-ARM64-Metal build
  (github.com/Lambda-Biolab/deepvariant-macos-arm64-metal) — Keoni has vetted and trusts it.
- **Aligners:** minimap2 for the fast smoke run; classic **bwa-mem** for the accuracy-grade call
  (DeepVariant's WGS model is BWA-trained). 32 GB rules out bwa-mem2 (28 GB index).
- Reference = `GRCh38_no_alt_analysis_set` (chr-prefixed). gnomAD = **full** per-chrom (not slim).

## Working style
- **Each stage writes a NEW file** — never mutate intermediates (resumable, diffable). `--force`
  archives the old output to `.bak-<ts>`.
- Watch the **contig-naming + left-align** gotcha (`DESIGN.md` §9) — silent failure if wrong.
  ClinVar is normalized into the matching form by `download.sh`, not by `wgs`.
- DeepVariant quirks: `postprocess_variants --cpus 1` (mandatory); don't interrupt `make_examples`.
- The setup stages are **macOS-only** (Homebrew + Apple-Silicon VEP/DeepVariant builds).

## Common commands
```
wgs status                       # every sample × stage: DONE / PENDING / BLOCKED(why) / size
wgs db                           # is the reference drive mounted & complete?
wgs run --sample Jonathan        # annotate-only (prompts per stage; --yes to skip)
wgs run --sample Keoni.minimap2  # full pipeline
wgs --help                       # full help with examples
```
Run as `.venv/bin/python wgs.py …`. See `RUNBOOK.md` for the full command surface and for reading
the annotated VCF (`bcftools +split-vep`).
