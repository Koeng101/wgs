#!/bin/bash
# db/download.sh -- download / update all reference databases for the WGS pipeline.
# Lives on the external 1 TB drive at <drive>/db/. Idempotent: every download uses
# `curl -C -` so re-running RESUMES partial files. Run a target, or `all`.
#
#   ./download.sh gnomad-exomes     # ~185 GB  (24 chr sites VCFs + .tbi)
#   ./download.sh gnomad-genomes    # ~524 GB  (24 chr sites VCFs + .tbi)  <- the big one
#   ./download.sh clinvar           # ~0.2 GB  (NCBI weekly; chr-renamed + normalized here)
#   ./download.sh gwas              # ~0.7 GB  (EBI GWAS Catalog, refreshed ~weekly)
#   ./download.sh reference         # ~3 GB    (GRCh38 no_alt FASTA + faidx + minimap2 index)
#   ./download.sh vep               # ~26 GB   (Ensembl VEP 115 GRCh38 indexed cache)
#   ./download.sh bwa-index         # ~5 GB    (OPTIONAL BWA-MEM index; needs `brew install bwa`)
#   ./download.sh snpedia           # built by the pipeline's Python crawler (see UPDATE.md)
#   ./download.sh all               # everything (gnomAD makes this a multi-hour/day run)
#
# Targets produce READY-TO-USE files: wgs.py reads this directory in place (`wgs run --db <here>`)
# and does NO downloading or prep of its own. `reference` builds the minimap2 index; `clinvar`
# chr-renames + normalizes. Tools needed on PATH: curl samtools bcftools tabix minimap2 (bwa for
# the optional index). On macOS: `brew install samtools bcftools minimap2`.
#
# After any download, log it:  echo "$(date -u) <target> <source-version>" >> VERSIONS.txt
set -uo pipefail
DB="$(cd "$(dirname "$0")" && pwd)"
log(){ echo "[$(date '+%H:%M:%S')] $*"; }

dl(){ # dl <url> <dest>   (resumable; skips if already complete-ish)
  curl -fL -C - --retry 5 --retry-delay 10 -o "$2" "$1" && echo "$(date -u +%F)  $(basename "$2")" >> "$DB/VERSIONS.txt"
}

gnomad(){ # gnomad <exomes|genomes>
  local kind="$1" base="https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/$1"
  mkdir -p "$DB/gnomad/v4.1/$kind"; cd "$DB/gnomad/v4.1/$kind"
  for c in {1..22} X Y; do
    f="gnomad.$kind.v4.1.sites.chr$c.vcf.bgz"
    log "gnomad $kind chr$c ..."
    dl "$base/$f" "$f"
    dl "$base/$f.tbi" "$f.tbi"
  done
  log "gnomad $kind done -> $DB/gnomad/v4.1/$kind"
}

clinvar(){ # NCBI ClinVar GRCh38 (weekly). Download raw, then produce the chr-prefixed, canonical-
           # chrom, left-aligned + biallelic form wgs annotates against — clinvar_GRCh38.vcf.gz.
  mkdir -p "$DB/clinvar"; cd "$DB/clinvar"
  local ref="$DB/reference/GRCh38_no_alt_analysis_set.fa"
  [ -s "$ref" ] || { echo "ERROR: clinvar needs the reference FASTA first: ./download.sh reference"; return 1; }
  dl "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz" clinvar.vcf.gz
  dl "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz.tbi" clinvar.vcf.gz.tbi
  # NCBI ClinVar is numeric-contig (1, MT) and carries scaffolds (NT_*/NW_*); the reference and
  # DRAGEN/DeepVariant VCFs are chr-prefixed and have only canonical chroms. Rename to chr*, drop
  # scaffolds (else `norm` faidx-fails), then `norm -m -any` so POS/REF/ALT match the targets.
  local cmap="$DB/clinvar/chr_map.txt"
  { for c in $(seq 1 22) X Y; do echo "$c chr$c"; done; echo "MT chrM"; } > "$cmap"
  local canon; canon="$(printf 'chr%s,' $(seq 1 22) X Y M)"; canon="${canon%,}"
  bcftools annotate --rename-chrs "$cmap" clinvar.vcf.gz -Oz -o clinvar.chr.vcf.gz && tabix -f -p vcf clinvar.chr.vcf.gz
  bcftools view -t "$canon" clinvar.chr.vcf.gz | bcftools norm -m -any -f "$ref" -Oz -o clinvar_GRCh38.vcf.gz
  tabix -f -p vcf clinvar_GRCh38.vcf.gz
  rm -f clinvar.chr.vcf.gz clinvar.chr.vcf.gz.tbi
  log "clinvar -> $DB/clinvar/clinvar_GRCh38.vcf.gz (chr-renamed + normalized)"
}

gwas(){ # EBI GWAS Catalog full associations (zip of one big TSV)
  mkdir -p "$DB/gwas"; cd "$DB/gwas"
  dl "https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/gwas-catalog-associations_ontology-annotated-full.zip" gwas_assoc.zip
  unzip -o gwas_assoc.zip >/dev/null && mv -f gwas-catalog-download-associations*-full.tsv gwas_associations.tsv && rm -f gwas_assoc.zip
  log "gwas -> $DB/gwas/gwas_associations.tsv"
}

reference(){ # GRCh38 no_alt analysis set (ucsc_ids, chr-prefixed) + faidx + minimap2 short-read index
  mkdir -p "$DB/reference"; cd "$DB/reference"
  dl "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz" GRCh38_no_alt_analysis_set.fa.gz
  gunzip -kf GRCh38_no_alt_analysis_set.fa.gz && samtools faidx GRCh38_no_alt_analysis_set.fa
  # minimap2 short-read index — the annotation pipeline's default aligner reads this in place.
  minimap2 -x sr -d GRCh38.sr.mmi GRCh38_no_alt_analysis_set.fa
  log "reference -> $DB/reference (FASTA + faidx + minimap2 index)"
}

bwa_index(){ # OPTIONAL: BWA-MEM index for the accuracy-grade re-run (DeepVariant's WGS model is
             # BWA-trained). ~5 GB, ~1 h. Not in `all`. Needs `brew install bwa`.
  cd "$DB/reference" || { echo "run ./download.sh reference first"; return 1; }
  command -v bwa >/dev/null || { echo "ERROR: bwa not on PATH (brew install bwa)"; return 1; }
  bwa index GRCh38_no_alt_analysis_set.fa
  log "bwa-index -> $DB/reference/GRCh38_no_alt_analysis_set.fa.{amb,ann,bwt,pac,sa}"
}

vep(){ # Ensembl VEP 115 GRCh38 indexed cache
  mkdir -p "$DB/vep"; cd "$DB/vep"
  dl "https://ftp.ensembl.org/pub/release-115/variation/indexed_vep_cache/homo_sapiens_vep_115_GRCh38.tar.gz" homo_sapiens_vep_115_GRCh38.tar.gz
  tar -xzf homo_sapiens_vep_115_GRCh38.tar.gz
}

snpedia(){ echo "SNPedia is crawled by the pipeline (Python + SemanticMediaWiki Ask). See UPDATE.md section SNPedia."; }

# --- concurrency lock: two writers + `curl -C -` on the same file = corruption. Refuse it. ---
TARGET="${1:-help}"
LOCK="$DB/.lock-$TARGET"
if ! mkdir "$LOCK" 2>/dev/null; then
  oldpid="$(cat "$LOCK/pid" 2>/dev/null)"
  if [ -n "$oldpid" ] && kill -0 "$oldpid" 2>/dev/null; then
    echo "ERROR: '$TARGET' is already running (pid $oldpid). Not starting a second writer."; exit 1
  fi
  echo "removing stale lock for '$TARGET'"; rm -rf "$LOCK"; mkdir "$LOCK"
fi
echo $$ > "$LOCK/pid"; trap 'rm -rf "$LOCK"' EXIT INT TERM

case "$TARGET" in
  gnomad-exomes)  gnomad exomes ;;
  gnomad-genomes) gnomad genomes ;;
  clinvar) clinvar ;;  gwas) gwas ;;  reference) reference ;;  vep) vep ;;  snpedia) snpedia ;;
  bwa-index) bwa_index ;;
  all) reference; vep; clinvar; gwas; gnomad exomes; gnomad genomes ;;
  *) sed -n '2,30p' "$0"; exit 1 ;;
esac
