# WGS interpretation pipeline — DESIGN

Status: built and proven end-to-end on the **M1 Max Mac Studio (32 GB)**.
Authored on the Linux box (`/home/koeng/sequencing`); travelled via rsync to the Mac where
compute is local. The driver is `wgs.py` (one file); operational details are in `RUNBOOK.md`.

---

## 1. Goal

Reproduce — locally and from scratch — the kind of whole-genome interpretation a friend
produced for Keoni (`keoni_annotated.xlsx`), and run it on Jonathan's and Rachel's genomes.

End product: an **agent-ready annotated VCF** — every variant normalized and cross-referenced
against the clinical + population databases (VEP gene/consequence/HGVS/rsID, ClinVar, full
gnomAD v4.1), so a downstream agent layer can reason over one record at a time. We do **not**
pre-filter: the deliverable is the *complete* annotated callset, and selection is left to the
consumer.

We care most about **accuracy**. Multi-day runs are acceptable.

## 2. What the reference artifact actually is

`keoni_annotated.xlsx` was produced by **Sequencing.com's "Genome Explorer"** (≈90% confident
from column fingerprinting). It is fundamentally a **ClinVar + gnomAD + dbSNP + VEP annotation**
of a personal genome, themed into sheets (ATHLETIC / COGNITIVE / LONGEVITY / RISK / RARE / MISC
/ SUMMARY). Each row = one variant cross-referenced against clinical and population databases.
We reproduce the *data*; the themed selection is a consumer concern, not part of this pipeline.

This xlsx doubles as a **validation oracle**: once we call Keoni's genome ourselves, our output
for the same rsIDs/genotypes/classifications should match it.

## 3. Inputs on hand

| File | What | Entry point |
|---|---|---|
| `fq/KeoniGandall-...30x-WGS-...1.fq.gz` (+`.2.`) | Keoni 30x WGS paired reads (Sequencing.com) | `align` — full pipeline (test case) |
| `vcf/JonathanWallis.vcf.gz` | DRAGEN germline VCF, GRCh38, chr-prefixed, ~4–5M variants, no rsIDs | `annotate` — annotate only |
| `vcf/RachelWallis.vcf.gz` | same | `annotate` — annotate only |
| `keoni_annotated.xlsx` | the Sequencing.com report → **validation oracle** | — |

J&R arrive as DRAGEN VCFs, so they **skip align + call** and enter at `annotate`. Only Keoni
runs the full pipeline, which is also how we validate against the oracle.

## 4. Hardware & key constraints

M1 Max Mac Studio, 32 GB. No CUDA, but **Metal** (used by the DeepVariant build below).
- 32 GB rules out **bwa-mem2** (≈28 GB index). Accuracy-grade aligner = **classic bwa-mem**
  (≈5 GB). For the first end-to-end smoke test we use **minimap2** (faster) — see §6.
- Tools that run **native ARM**: minimap2, bwa, samtools, bcftools, VEP (Perl).
- DeepVariant: official Google image is x86-only and **crashes on Apple Silicon** (AVX not
  emulated). We use the community native-ARM Metal build (§5).
- **Reference databases live on an external drive, not the internal disk** — gnomAD v4.1 alone
  is ~700 GB. `wgs.py` reads them *in place* (`--db PATH`); see §9.

## 5. Tool decisions (with reasons)

| Job | Tool | Why |
|---|---|---|
| Align (smoke test) | **minimap2 `-ax sr`** | already installed, fast; get plumbing working first |
| Align (accuracy run) | **bwa-mem (classic)** | DeepVariant's WGS model was *trained on BWA-MEM*; minimap2 is mildly off-distribution. Switch to bwa for the final accuracy-grade call |
| Sort / markdup | **samtools** | native ARM; CRAM output to save disk |
| Call variants | **DeepVariant 1.9, macOS ARM64 Metal build** — github.com/Lambda-Biolab/deepvariant-macos-arm64-metal | ≈ DRAGEN accuracy (closest open match to J&R's DRAGEN VCFs); SNP F1 0.9978 / indel F1 0.9966; Metal+CoreML gives ~6× speedup. Trusted by Keoni |
| Normalize | **bcftools norm -m -any** | split multiallelics + left-align before DB matching (required) |
| Annotate (genes/ClinVar) | **Ensembl VEP** (offline cache) + `--custom` ClinVar | computes rsID + gene + HGVSp natively and attaches ClinVar in the same pass (CSQ); Apache-2.0 |
| Annotate (population) | **bcftools annotate** vs full gnomAD | per-chromosome overlay pulling **all ~240 gnomAD v4.1 INFO fields** (prefixed `gnomADg_`); no slim file, nothing dropped |
| Pharmacogenomics | **PharmCAT** (later, optional) | the "Medication" category; CPIC/PharmGKB-backed star-allele calling |

Rejected: bcftools `call` (weak indels), GATK (a tier below DeepVariant on indels; loses Intel
accelerators on ARM anyway), ANNOVAR (non-commercial license).

DeepVariant build gotchas (from repo): run `postprocess_variants` with `--cpus 1` (segfaults
otherwise); `make_examples` corrupts output if interrupted — the runner wipes its work dir before
each (re)run to cover this.

## 6. Pipeline — three immutable stages (each arrow writes a NEW file)

```
fq/Keoni.R1.fq.gz + R2.fq.gz                              raw reads (~60 GB)
   │  STAGE align:  minimap2 -ax sr  (smoke)  /  bwa-mem  (accuracy)
   │                | samtools fixmate -m | sort | markdup   → CRAM
   ▼
align/{key}.markdup.cram (+.crai)                         aligned, dup-marked (~33 GB)
   │  STAGE deepvariant:  DeepVariant (Metal build), --model_type=WGS
   ▼
vcf/{key}.dv.vcf.gz (+ .g.vcf.gz)                         raw calls (≈ J&R quality)
   │  STAGE annotate  ◀── J&R (DRAGEN VCF) ENTER HERE, via raw_vcf
   │    1. bcftools norm -m -any -f GRCh38.fa
   │       | VEP --cache --check_existing --hgvs --symbol --mane --canonical --pick
   │              --custom ClinVar            → work/{key}.vep.tmp.vcf.gz  (temp checkpoint)
   │    2. gnomAD overlay: per-chromosome bcftools annotate, all ~240 fields → gnomADg_*
   ▼
annot/{key}.annotated.vcf.gz (+.tbi)                      THE DELIVERABLE — agent-ready
```

`annotate` is a single `wgs` stage but two internal steps: the **VEP pass** (the ~2 h expensive
part, cache + ClinVar `--custom`) writes a temp VCF, then the **gnomAD overlay** ping-pongs
through two temps doing one `bcftools annotate` per chromosome (each pass touches only its contig
and passes everything else through untouched, so the header grows consistently and nothing is
dropped). With `use_gnomad = false` the VEP temp *is* the output (ClinVar-only) — e.g. when the
drive is unplugged.

Properties: every stage is a separate file → resumable, diffable, cacheable. A `.meta.json`
success marker per `(sample, stage)` drives DONE/PENDING/BLOCKED; `--force` archives the existing
output to `.bak-<ts>` before redoing. Re-running annotation never re-touches the multi-hour align.

Side-branch (later): PharmCAT on the normalized VCF → Medication calls.

## 7. What's in the annotated VCF (the agent-ready record)

No flattening to a table and no SQLite — the annotated VCF *is* the interface. Per normalized
variant it carries:

```
identity     CHROM, POS, REF, ALT  + VEP Existing_variation (rsID)
gene         SYMBOL, Gene, MANE_SELECT, HGVSc, HGVSp, Consequence, IMPACT, CANONICAL   (VEP CSQ)
your_call    GT, DP, AD, GQ, FILTER  (FORMAT — is the call even real?)
prior_known  ClinVar CLNSIG / CLNREVSTAT / CLNDN / ALLELEID   (in CSQ, via VEP --custom)
population   gnomADg_AF, gnomADg_AF_grpmax, gnomADg_nhomalt, … all ~240 gnomAD v4.1 fields
```

`--pick` gives one consequence row per variant. The downstream agent layer reads records
directly (e.g. `bcftools +split-vep` to TSV on demand) and decides what's interesting — rarity,
panel membership, priority — at *consumption* time. The pipeline deliberately ships everything.

## 8. Reference databases (on the external drive, consumed in place)

`wgs.py` is a pure consumer: it downloads and prepares nothing. A drive is provisioned once by
**`download.sh`** (which lives both in this repo and on the drive), and `wgs run --db PATH` reads
that directory in place — nothing is copied to the internal disk. Layout under `<db>/`:

| Path | Data | Notes |
|---|---|---|
| `reference/GRCh38_no_alt_analysis_set.fa` (+`.fai`, `.mmi`) | **`GRCh38_no_alt_analysis_set`** (chr-prefixed, decoys+HLA) — the DeepVariant WGS standard, ~3 GB | `download.sh reference` builds faidx + minimap2 `.mmi`; `bwa-index` is optional (~5 GB) |
| `vep/homo_sapiens/115_GRCh38/` | Ensembl VEP 115 GRCh38 indexed cache, ~26 GB | `download.sh vep` |
| `clinvar/clinvar_GRCh38.vcf.gz` | ClinVar GRCh38, weekly, ~0.2 GB | `download.sh clinvar` **chr-renames + `norm`s it here** (see §9) so it's ready to use |
| `gnomad/v4.1/genomes/gnomad.genomes.v4.1.sites.{chrom}.vcf.bgz` | **full** gnomAD v4.1 genomes, ~524 GB (24 per-chrom files, all 240 INFO fields) | `download.sh gnomad-genomes`; not a slim AF-only file |

`config.toml` `[db].root` sets the default drive; `--db PATH` overrides per run. `wgs db` prints
a present/missing/size table for every required file so you can confirm the drive before a run.

## 9. Contig-naming hygiene (the most common silent failure)

Our VCFs and the GRCh38 reference are `chr`-prefixed. NCBI ClinVar ships numeric contigs
(`1`, `MT`) with scaffolds (`NT_*`/`NW_*`). A mismatch makes annotation **silently return
nothing** (no error). So `download.sh clinvar` renders ClinVar into the matching form *before*
it ever reaches `wgs`: `bcftools annotate --rename-chrs` to `chr*`, drop scaffolds (keep
`chr1..22,X,Y,M`), then `bcftools norm -m -any -f <ref>` so POS/REF/ALT line up with the
targets. gnomAD's per-chrom files are already `chr`-prefixed and canonical. Inside the pipeline,
the `annotate` stage always `bcftools norm`s the input first, for the same reason.

## 10. Runtime estimate — full pipeline on Keoni, M1 Max 32 GB

Extrapolated from the Lambda repo's M1 Max benchmark (HG003 chr20 fast-pipeline 3m21s × ~48):

| Stage | minimap2 path | bwa-mem (accuracy) path |
|---|---|---|
| `align` (align + sort + markdup) | ~8–11 h | ~14–20 h |
| `deepvariant` (Metal+CoreML) | ~4–5 h | ~4–5 h |
| `annotate` (norm + VEP + gnomAD overlay) | ~2–3 h | ~2–3 h |
| **Total** | **~16–18 h** | **~1–1.3 days** |

Plan: **minimap2 first** to prove the whole chain end-to-end on Keoni (~¾ day), validate against
the xlsx oracle, then re-run align+call with **bwa-mem** for the accuracy-grade result. J&R
annotation is ~2–3 h each once the drive is attached.

## 11. Validation against the oracle

After Keoni's `annotate`: extract the rsIDs listed in `keoni_annotated.xlsx`, intersect with the
annotated VCF (e.g. `bcftools +split-vep`), and confirm (a) we called the same genotype ("YOU"
column) and (b) our ClinVar classification matches. High overlap ⇒ pipeline is sound and J&R
outputs are trustworthy. (The completed run already shows the expected APOE het 0/1 at DP=48,
AF≈15.7%, matching expectations.)

## 12. Execution order

1. **Provision the drive** with `download.sh`: `reference` and `vep` (gate annotation),
   `clinvar`, and `gnomad-genomes` (the long, multi-day download). Confirm with `wgs db`.
2. **Host software** (`wgs setup`, macOS/Homebrew only): bwa, VEP (built from source), and the
   DeepVariant Metal build (via the Lambda repo's documented tap — *confirm the tap before
   tapping*). On Linux, install these however you like.
3. **Keoni smoke test**: minimap2 path, `wgs run --sample Keoni.minimap2`. Validate vs oracle (§11).
4. **Keoni accuracy run**: `wgs run --sample Keoni.bwa` (needs the optional bwa index).
5. **J&R**: `wgs run --sample Jonathan` / `--sample Rachel` (annotate-only, from the DRAGEN VCFs).
6. (Later) PharmCAT pass; build the agent layer over `annot/*.annotated.vcf.gz`.

See `CLAUDE.md` for the quick-start and `RUNBOOK.md` for the command reference.
