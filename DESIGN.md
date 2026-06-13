# WGS interpretation pipeline — DESIGN

Status: design complete, ready to execute on the **M1 Max Mac Studio (32 GB)**.
Authored on the Linux box (`/home/koeng/sequencing`); travels via rsync to the Mac where compute is local.

---

## 1. Goal

Reproduce — locally and from scratch — the kind of whole-genome interpretation report a
friend produced for Keoni (`vcf/WGS Keoni 6 2025.xlsx`), and run it on Jonathan's and
Rachel's genomes. End product: a **filtered, agent-ready variant table** that a cluster of
research agents can fan out over, one variant per row.

We care most about **accuracy**. Multi-day runs are acceptable.

## 2. What the reference artifact actually is

`vcf/WGS Keoni 6 2025.xlsx` was produced by **Sequencing.com's "Genome Explorer"** (≈90%
confident from column fingerprinting). It is fundamentally a **ClinVar + gnomAD + dbSNP +
VEP annotation** of a personal genome, themed into sheets (ATHLETIC / COGNITIVE / LONGEVITY
/ RISK / RARE / MISC / SUMMARY). Each row = one variant cross-referenced against clinical and
population databases. We are reproducing the *data*, with our own schema (not their columns).

This xlsx doubles as a **validation oracle**: once we call Keoni's genome ourselves, our
output for the same rsIDs/genotypes/classifications should match it.

## 3. Inputs on hand

| File | What | Stage start |
|---|---|---|
| `fq/KeoniGandall-...30x-WGS-...1.fq.gz` (+`.2.`) | Keoni 30x WGS paired reads (Sequencing.com) | Stage 0 — full pipeline (test case) |
| `vcf/JonathanWallis.vcf.gz` | DRAGEN germline VCF, GRCh38, chr-prefixed, ~4–5M variants, no rsIDs | Stage 2b — annotate only |
| `vcf/RachelWallis.vcf.gz` | same | Stage 2b — annotate only |
| `vcf/WGS Keoni 6 2025.xlsx` | the Sequencing.com report → **validation oracle** | — |

J&R arrive as VCFs (DRAGEN), so they **skip stages 0–2**. Only Keoni runs the full pipeline,
which is also how we validate against the oracle.

## 4. Hardware & key constraints

M1 Max Mac Studio, 32 GB. No GPU CUDA, but **Metal** (used by the DeepVariant build below).
- 32 GB rules out **bwa-mem2** (≈28 GB index). Accuracy-grade aligner = **classic bwa-mem**
  (≈5 GB). For the first end-to-end smoke test we use **minimap2** (faster) — see §6.
- Tools that run **native ARM**: minimap2, bwa, samtools, bcftools, VEP (Perl).
- DeepVariant: official Google image is x86-only and **crashes on Apple Silicon** (AVX not
  emulated). We use the community native-ARM Metal build (§5).

## 5. Tool decisions (with reasons)

| Job | Tool | Why |
|---|---|---|
| Align (smoke test) | **minimap2 `-ax sr`** | already installed, fast; get plumbing working first |
| Align (accuracy run) | **bwa-mem (classic)** | DeepVariant's WGS model was *trained on BWA-MEM*; minimap2 is mildly off-distribution. Switch to bwa for the final accuracy-grade call |
| Sort / markdup | **samtools** | native ARM; CRAM output to save disk |
| Call variants | **DeepVariant 1.9, macOS ARM64 Metal build** — github.com/Lambda-Biolab/deepvariant-macos-arm64-metal | ≈ DRAGEN accuracy (closest open match to J&R's DRAGEN VCFs); SNP F1 0.9978 / indel F1 0.9966; Metal+CoreML gives ~6× speedup. Trusted by Keoni |
| Normalize | **bcftools norm** | split multiallelics + left-align before DB matching (required) |
| Annotate | **Ensembl VEP** (offline cache) + `--custom` ClinVar + `--custom` gnomAD | computes rsID + gene + HGVSp natively, attaches ClinVar/gnomAD in one pass; Apache-2.0 (free any use) |
| Flatten | **bcftools +split-vep** | VEP CSQ → TSV columns |
| Pharmacogenomics | **PharmCAT** (later, optional) | the "Medication" category; CPIC/PharmGKB-backed star-allele calling |

Rejected: bcftools `call` (weak indels), GATK (a tier below DeepVariant on indels; loses Intel
accelerators on ARM anyway), ANNOVAR (non-commercial license).

DeepVariant build gotchas (from repo): run `postprocess_variants` with `--cpus 1` (segfaults
otherwise); `make_examples` corrupts output if interrupted — our per-stage checkpointing covers this.

## 6. Pipeline — staged immutable artifacts (each arrow writes a NEW file)

```
fq/Keoni.R1.fq.gz + R2.fq.gz                              STAGE 0  raw reads (~60 GB)
   │  minimap2 -ax sr   (smoke test)  /  bwa-mem  (accuracy run)
   │  | samtools fixmate -m | samtools sort | samtools markdup   → CRAM
   ▼
align/Keoni.markdup.cram (+.crai)                         STAGE 1  aligned, dup-marked (~45 GB)
   │  DeepVariant (Metal build), --model_type=WGS
   ▼
vcf/Keoni.dv.vcf.gz (+ .g.vcf.gz)                         STAGE 2  raw calls (≈ J&R quality)
   │  bcftools norm -m -any -f GRCh38.fa
   ▼
work/Keoni.norm.vcf.gz                                    STAGE 2b normalized   ← J&R START HERE
   │  VEP --check_existing --hgvs --symbol --mane
   │      --custom ClinVar   --custom gnomAD-AF
   ▼
annot/Keoni.vep.vcf.gz  →  annot/Keoni.full.tsv           STAGE 3  "EVERYTHING" annotated
   │  bucket A (known)  ∪  bucket B (rare + in panel)
   ▼
report/Keoni.filtered.tsv (+ agent_fills columns)         STAGE 4  agent-ready artifact
```

Side-branch: PharmCAT on `work/Keoni.norm.vcf.gz` → `report/Keoni.pgx.tsv` (Medication rows).

Properties: every stage is a separate file → resumable, diffable, cacheable. Re-running the
stage-4 filter never re-touches the multi-hour alignment.

## 7. Stage 4 filter — the two buckets (config-driven; we iterate)

- **Bucket A — "well known"**: keep any variant with a **ClinVar** record (tunable by review-
  star floor), any **PharmCAT/PharmGKB** pgx variant, any **GWAS-catalog** trait SNP. =
  database membership.
- **Bucket B — "rare in something interesting"**: keep variants that are **rare** (gnomAD AF
  below threshold, e.g. <0.1%, or absent) **AND protein-altering AND in a curated gene panel**.
  Seed panels from the xlsx's own categories (EPAS1/ACTN3 athletic; BDNF/OXTR/DRD4 cognitive;
  PON1/APOE/KL longevity; …) and grow them.

Final = A ∪ B, de-duplicated, each row tagged with **which rule caught it** and **which
panel/category** → free routing metadata for the agent cluster.

## 8. Agent-ready row schema (Keoni's sign-off)

```
identity     chrom, pos, ref, alt, rsid, hgvs_g
gene         gene, mane_transcript, hgvs_c, hgvs_p, consequence, severity
your_call    genotype, zygosity, DP, allele_balance, GQ, FILTER     ← is the call even real?
population   gnomad_af, gnomad_af_popmax, n_homozygotes
prior_known  clinvar_sig, clinvar_stars, clinvar_condition, clinvar_id,
             pgx_gene/cpic, gwas_trait/risk_allele/effect_size/pmid
routing      bucket(A|B), panel(cognitive|longevity|…), priority_score
agent_fills  research_summary, confidence, sources    ← blank; the agent cluster writes back here
```

## 9. Reference data to fetch once on the Mac (~80 GB, fits 1 TB / well under budget)

| Data | Notes |
|---|---|
| GRCh38 reference FASTA | **`GRCh38_no_alt_analysis_set`** (chr-prefixed, decoys+HLA) — the DeepVariant WGS standard. ~3 GB. Build minimap2 `.mmi` and `bwa index`. |
| VEP GRCh38 cache | ~26 GB. `vep_install`/`--AUTO cf` or download the indexed cache. |
| ClinVar GRCh38 VCF | ~0.2 GB, monthly. `ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz` |
| gnomAD v4.1 AF (slim) | strip to AF-only or use slivar gnotate / af-only VCF. A few GB. CC0. |
| dbSNP (optional) | ~25 GB — only if we want rsIDs on *every* variant vs just ClinVar/known ones. VEP cache already supplies `--check_existing` rsIDs, so likely skip at first. |

**Contig-naming hygiene (most common silent failure):** our VCFs and the GRCh38 reference are
`chr`-prefixed. ClinVar/gnomAD GRCh38 VCFs are usually `chr`-prefixed too — *verify each* and
`bcftools annotate --rename-chrs` any that aren't. A mismatch makes annotation silently return
nothing (no error). And always `bcftools norm` (left-align) before matching ClinVar/gnomAD.

## 10. Runtime estimate — full pipeline on Keoni, M1 Max 32 GB

Extrapolated from the Lambda repo's M1 Max benchmark (HG003 chr20 fast-pipeline 3m21s × ~48):

| Stage | minimap2 path | bwa-mem (accuracy) path |
|---|---|---|
| Align + sort + markdup | ~8–11 h | ~14–20 h |
| DeepVariant (Metal+CoreML) | ~4–5 h | ~4–5 h |
| norm + VEP + flatten | ~2 h | ~2 h |
| filter | minutes | minutes |
| **Total** | **~16–18 h** | **~1–1.3 days** |

Plan: **minimap2 first** to prove the whole chain end-to-end on Keoni (~¾ day), validate
against the xlsx oracle, then re-run alignment+calling with **bwa-mem** for the accuracy-grade
result. J&R annotation (stage 2b→4) is ~2 h each once the DBs are in place.

## 11. Validation against the oracle

After Keoni stage 3/4: extract the rsIDs listed in `vcf/WGS Keoni 6 2025.xlsx`, intersect with
`annot/Keoni.full.tsv`, and confirm (a) we called the same genotype ("YOU" column) and (b) our
ClinVar classification matches. High overlap ⇒ pipeline is sound and J&R outputs are trustworthy.

## 12. Execution order

1. **Mac setup**: install tools (Homebrew: minimap2, bwa, samtools, bcftools, ensembl-vep;
   DeepVariant via the Lambda repo's documented install — README shows a `brew tap` +
   `brew install deepvariant`, *confirm exact tap name in the repo*). Fetch reference data (§9).
   Start the VEP cache + gnomAD downloads first — they gate stage 3 and are the long download.
2. **Keoni smoke test**: minimap2 path, stages 0→4. Validate vs oracle (§11).
3. **Keoni accuracy run**: swap aligner to bwa-mem, re-run stages 1→2 (annotation reuses §3+).
4. **J&R**: stages 2b→4 on the existing VCFs.
5. (Later) PharmCAT pass; build the agent cluster over `report/*.filtered.tsv`.

See `CLAUDE.md` for the quick-start the Mac session should read first.
