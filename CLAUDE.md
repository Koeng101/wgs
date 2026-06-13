# Continuation — WGS interpretation pipeline (read me first)

This folder was rsynced from a Linux box where the design was worked out with Claude.
**Compute now runs locally here on the M1 Max Mac Studio (32 GB).**

## What this is
Build a local, accuracy-first pipeline that turns whole-genome data into an **agent-ready
variant table**. Full design (decisions, reasons, schema, runtimes, validation) is in
**`DESIGN.md` — read it before doing anything.** This file is just the quick-start.

## State of play
- **Design: complete.** No open architectural questions. Tool/version choices are locked
  (see `DESIGN.md` §5).
- **Nothing has run yet.** No tools installed, no reference data fetched on this Mac.
- Data present in this folder:
  - `fq/` — Keoni's 30x WGS paired FASTQs (the test case; confirm both R1 and R2 are fully synced)
  - `vcf/JonathanWallis.vcf.gz`, `vcf/RachelWallis.vcf.gz` — DRAGEN VCFs (annotate-only)
  - `vcf/WGS Keoni 6 2025.xlsx` — the Sequencing.com report we're reproducing = **validation oracle**

## Decisions locked in
- **Caller:** DeepVariant 1.9 macOS-ARM64-Metal build
  (github.com/Lambda-Biolab/deepvariant-macos-arm64-metal) — Keoni has vetted and trusts it.
- **First run: minimap2 + Keoni's genome**, full chain stages 0→4, to prove plumbing fast,
  then validate against the xlsx oracle.
- **Then:** re-run alignment with classic **bwa-mem** for the accuracy-grade call (DeepVariant's
  WGS model is trained on BWA-MEM). Then annotate Jonathan & Rachel (they start at stage 2b).
- 32 GB rules out bwa-mem2 (28 GB index). Reference = `GRCh38_no_alt_analysis_set` (chr-prefixed).

## Immediate next steps (the Mac session should do these)
1. Confirm `fq/` R1+R2 fully synced; check `nproc`/RAM/free disk.
2. Install via Homebrew: `minimap2 bwa samtools bcftools ensembl-vep` + DeepVariant (Lambda repo
   tap — confirm exact tap name in its README).
3. **Start the long downloads first** (they gate stage 3): VEP GRCh38 cache (~26 GB), gnomAD v4.1
   AF (slim), ClinVar GRCh38 VCF; and the GRCh38_no_alt reference FASTA (+ minimap2/bwa indexes).
4. Run the minimap2 smoke test on Keoni (stages 0→4 in `DESIGN.md` §6), writing each stage to its
   own file under `align/ work/ vcf/ annot/ report/`.
5. Validate vs oracle (`DESIGN.md` §11).

## Working style
- **Each filter/stage writes a NEW file** — never mutate intermediates (resumable, diffable).
- Watch the **contig-naming + left-align** gotcha (`DESIGN.md` §9) — silent failure if wrong.
- DeepVariant build quirks: `postprocess_variants --cpus 1`; don't interrupt `make_examples`.
- The stage-4 filter and gene panels are expected to be **iterated** — keep them config-driven.

When you start, suggest writing a short implementation plan (exact commands per stage) into
`DESIGN.md` or a new `RUNBOOK.md`, then execute the minimap2 smoke test.
