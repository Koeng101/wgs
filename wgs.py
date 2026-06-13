#!/usr/bin/env python3
"""wgs.py — a single-file CLI that drives the WGS interpretation pipeline.

The pipeline is two phases: ALIGNMENT (fastq -> aligned CRAM -> DeepVariant VCF) and
ANNOTATION (VCF -> annotated VCF, with VEP + ClinVar [+ gnomAD]). The deliverable is
annot/<key>.annotated.vcf.gz. Design lives in DESIGN.md.

Modelled as a graph of immutable Stages. Each stage writes a NEW file; a stage is DONE iff
its outputs exist AND a success marker (.meta.json) was written — so an interrupted stage is
never mistaken for a finished one. Re-running skips DONE stages (resume), so the multi-hour
alignment is never redone to re-annotate.

Reference databases (FASTA, VEP cache, ClinVar, gnomAD) are NOT downloaded by this tool: they
are fetched + prepped by the drive's download.sh into one directory and read IN PLACE. Point
wgs at that directory with `--db PATH` (default: config [db].root).

Subcommands (see `wgs --help`):
    wgs status [--sample KEY]
    wgs db status [--db PATH]
    wgs run    [--sample KEY] [--only ID|--from ID] [--db PATH] [--yes] [--dry-run] [--force]
    wgs setup  [--only ID|--from ID] [--yes] [--dry-run]      # macOS software install only
    wgs logs   STAGE [--sample KEY]
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import threading
import time
import tomllib
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Optional

# ── rich (sole external dependency) ───────────────────────────────────────────
try:
    from rich.console import Console
    from rich.live import Live
    from rich.panel import Panel
    from rich.table import Table
    from rich.text import Text
    _HAVE_RICH = True
except ImportError:  # degrade to plain text rather than crash
    _HAVE_RICH = False

    class Console:  # minimal stand-in
        def print(self, *a, **k):
            msg = " ".join(str(x) for x in a)
            for tag in ("[bold]", "[/bold]", "[green]", "[/green]", "[red]", "[/red]",
                        "[yellow]", "[/yellow]", "[cyan]", "[/cyan]", "[dim]", "[/dim]"):
                msg = msg.replace(tag, "")
            print(msg)

console = Console()
CONFIG_PATH = Path(__file__).resolve().parent / "config.toml"


# ── config & layout ───────────────────────────────────────────────────────────
def load_config() -> dict:
    with open(CONFIG_PATH, "rb") as fh:
        return tomllib.load(fh)


class Layout:
    """Resolves all paths from config; creates output dirs on demand."""

    def __init__(self, cfg: dict):
        p = cfg["paths"]
        self.root = Path(p["root"])
        self.db = Path(cfg["db"]["root"])     # reference-DB root (external drive); read in place
        self.align = self.root / p["align"]
        self.work = self.root / p["work"]
        self.vcf = self.root / p["vcf"]
        self.annot = self.root / p["annot"]
        self.logs = self.root / p["logs"]
        self.meta = self.logs / "meta"
        self.locks = self.logs / "locks"

    def ensure_dirs(self):
        for d in (self.align, self.work, self.vcf, self.annot,
                  self.logs, self.meta, self.locks):
            d.mkdir(parents=True, exist_ok=True)


# ── samples ───────────────────────────────────────────────────────────────────
@dataclass
class Sample:
    name: str
    key: str
    entry: str
    aligner: str = ""
    seed: dict = field(default_factory=dict)  # role -> repo-relative path override


def load_samples(cfg: dict) -> list[Sample]:
    out = []
    for s in cfg.get("samples", []):
        seed = {}
        if "r1" in s:
            seed["fq_r1"] = s["r1"]
        if "r2" in s:
            seed["fq_r2"] = s["r2"]
        if "raw_vcf" in s:
            seed["raw_vcf"] = s["raw_vcf"]
        out.append(Sample(name=s["name"], key=s["key"], entry=s["entry"],
                           aligner=s.get("aligner", ""), seed=seed))
    return out


def find_sample(cfg: dict, ident: str) -> Sample:
    samples = load_samples(cfg)
    for s in samples:
        if ident in (s.key, s.name):
            return s
    # allow prefix match on key (e.g. "Keoni" is ambiguous → error)
    matches = [s for s in samples if s.key.startswith(ident) or s.name.startswith(ident)]
    if len(matches) == 1:
        return matches[0]
    if len(matches) > 1:
        die(f"ambiguous sample '{ident}': {[m.key for m in matches]}")
    die(f"unknown sample '{ident}'. Known: {[s.key for s in samples]}")


# ── artifact roles → paths ────────────────────────────────────────────────────
# Reference roles live at fixed paths (produced by setup stages); sample roles
# embed {key}. Each entry: (template, sidecars, is_dir).
# Reference roles resolve under [db].root (the external drive), in download.sh's layout.
def _ref_roles(cfg: dict) -> dict:
    r = cfg["reference"]
    return {
        "ref_fasta":  (r["fasta"], (".fai",), False),
        "mmi_index":  (r["mmi"], (), False),
        "bwa_index":  (r["bwa"], (), False),  # representative of the 5 bwa index files
        "vep_cache":  (f"{r['vep_cache_dir']}/homo_sapiens/{r['vep_release']}_{r['vep_assembly']}",
                       (), True),
        "clinvar":    (r["clinvar"], (".tbi",), False),
        # The gnomAD per-chromosome directory. The chr22 file doubles as the existence proof that
        # the drive is mounted and populated.
        "gnomad_dir": (r["gnomad_dir"],
                       ("/" + r["gnomad_file"].format(chrom="chr22"),), True),
    }


# Root-relative roles: software built under the repo (not on the DB drive).
def _root_roles(cfg: dict) -> dict:
    vd = cfg.get("tools", {}).get("vep_dir", "ensembl-vep")
    return {
        "vep_bin": (f"{vd}/vep", (), False),
    }


SAMPLE_ROLES = {
    "cram":          ("align/{key}.markdup.cram", (".crai",), False),
    "raw_vcf":       ("vcf/{key}.dv.vcf.gz", (".tbi",), False),
    "gvcf":          ("vcf/{key}.dv.g.vcf.gz", (".tbi",), False),
    # The single annotation output: norm + VEP(cache + --custom ClinVar)[+ gnomAD overlay].
    "annotated_vcf": ("annot/{key}.annotated.vcf.gz", (".tbi",), False),
}


@dataclass
class Resolved:
    path: Path
    sidecars: list[Path]
    is_dir: bool


def resolve(role: str, sample: Optional[Sample], cfg: dict, layout: Layout) -> Resolved:
    # seed override (e.g. DRAGEN VCF entering at norm, or the FASTQs)
    if sample and role in sample.seed:
        return Resolved(layout.root / sample.seed[role], [], False)
    ref_roles = _ref_roles(cfg)
    if role in ref_roles:
        tmpl, sides, is_dir = ref_roles[role]
        base = Path(tmpl) if Path(tmpl).is_absolute() else layout.db / tmpl
        return Resolved(base, [Path(str(base) + s) for s in sides], is_dir)
    root_roles = _root_roles(cfg)
    if role in root_roles:
        tmpl, sides, is_dir = root_roles[role]
        base = layout.root / tmpl
        return Resolved(base, [Path(str(base) + s) for s in sides], is_dir)
    if role in SAMPLE_ROLES:
        if sample is None:
            raise ValueError(f"sample role {role!r} needs a sample")
        tmpl, sides, is_dir = SAMPLE_ROLES[role]
        base = layout.root / tmpl.format(key=sample.key)
        return Resolved(base, [Path(str(base) + s) for s in sides], is_dir)
    raise KeyError(f"unknown role {role!r}")


def role_exists(role: str, sample: Optional[Sample], cfg: dict, layout: Layout) -> bool:
    r = resolve(role, sample, cfg, layout)
    if r.is_dir:
        ok = r.path.is_dir()
    else:
        ok = r.path.is_file() and r.path.stat().st_size > 0
    return ok and all(s.exists() for s in r.sidecars)


# ── command & stage model ─────────────────────────────────────────────────────
@dataclass
class Command:
    desc: str
    shell: str
    monitor: Optional[str] = None  # role whose file-size we poll for progress


@dataclass
class Ctx:
    cfg: dict
    layout: Layout
    sample: Optional[Sample]

    @property
    def threads(self) -> int:
        return self.cfg["compute"]["threads"]

    def rel(self, role: str) -> str:
        return str(resolve(role, self.sample, self.cfg, self.layout).path)


@dataclass
class Stage:
    id: str
    title: str
    kind: str                       # "setup" | "pipeline"
    inputs: Callable[[Ctx], list[str]]
    outputs: list[str]
    build: Callable[[Ctx], list[Command]]
    est_runtime: str = ""
    free_gb_required: float = 0.0
    interrupt_unsafe: bool = False
    done_fn: Optional[Callable[[Ctx], bool]] = None   # overrides file-based done check
    shared_sink: bool = False        # output is the shared mutable DB → never archive on --force


# ── stage registry ────────────────────────────────────────────────────────────
def _const(*roles):
    return lambda ctx: list(roles)


def _align_inputs(ctx: Ctx) -> list[str]:
    idx = "bwa_index" if ctx.sample and ctx.sample.aligner == "bwa" else "mmi_index"
    return ["fq_r1", "fq_r2", "ref_fasta", idx]


def _align_build(ctx: Ctx) -> list[Command]:
    s, t = ctx.sample, ctx.threads
    ref = ctx.rel("ref_fasta")
    r1, r2 = ctx.rel("fq_r1"), ctx.rel("fq_r2")
    cram = ctx.rel("cram")
    mem = ctx.cfg["compute"]["sort_mem_per_thread"]
    rg = rf"@RG\tID:{s.key}\tSM:{s.key}\tPL:ILLUMINA\tLB:{s.key}"
    sort_tmp = str(ctx.layout.work / f"{s.key}.sort")
    if s.aligner == "bwa":
        aligner = f"bwa mem -t {t} -R '{rg}' {ref} {r1} {r2}"
    else:
        aligner = f"minimap2 -ax sr -t {t} -R '{rg}' {ctx.rel('mmi_index')} {r1} {r2}"
    pipe = (f"{aligner} "
            f"| samtools fixmate -m -@ {t} - - "
            f"| samtools sort -@ {t} -m {mem} -T {sort_tmp} - "
            f"| samtools markdup -@ {t} --reference {ref} - {cram}")
    return [
        Command(f"align ({s.aligner}) + fixmate + sort + markdup → CRAM", pipe, monitor="cram"),
        Command("index CRAM", f"samtools index {cram}"),
    ]


def _dv_build(ctx: Ctx) -> list[Command]:
    s, cfg = ctx.sample, ctx.cfg
    ref = ctx.rel("ref_fasta")
    cram = ctx.rel("cram")
    scratch = str(ctx.layout.work / f"dv_{s.key}")
    cmd = (f"run_deepvariant --model_type={cfg['deepvariant']['model_type']} "
           f"--ref={ref} --reads={cram} "
           f"--output_vcf={ctx.rel('raw_vcf')} --output_gvcf={ctx.rel('gvcf')} "
           f"--num_shards={cfg['compute']['dv_shards']} "
           f"--intermediate_results_dir={scratch} "
           f"--postprocess_cpus={cfg['compute']['dv_postprocess_cpus']}")
    return [Command("DeepVariant (Metal, WGS model)", cmd, monitor="raw_vcf")]


# ── annotation helpers ────────────────────────────────────────────────────────
def _use_gnomad(cfg: dict) -> bool:
    return bool(cfg["reference"].get("use_gnomad", False))


def _vep_cmd(ctx: Ctx) -> str:
    # System Perl is hardened → VEP must be invoked by ABSOLUTE path.
    vd = ctx.cfg.get("tools", {}).get("vep_dir", "ensembl-vep")
    return f"perl {ctx.layout.root / vd / 'vep'}"


GNOMAD_CHROMS = [f"chr{c}" for c in list(range(1, 23)) + ["X", "Y"]]


def _gnomad_rename_spec(ctx: Ctx) -> str:
    """Read one gnomAD file's header and return a bcftools `-c` spec that copies EVERY INFO
    field, prefixed `gnomADg_` (so nothing collides with the sample's own INFO). Header-only
    read — instant even on the 40 GB files. Requires the drive mounted."""
    r = ctx.cfg["reference"]
    gdir = ctx.rel("gnomad_dir")   # db-rooted absolute path on the drive
    f = f"{gdir}/{r['gnomad_file'].format(chrom='chr22')}"
    out = subprocess.run(["bcftools", "view", "-h", f], capture_output=True, text=True)
    if out.returncode != 0:
        die(f"can't read gnomAD header at {f} (drive mounted?): {out.stderr.strip()}")
    ids = [ln.split("ID=", 1)[1].split(",", 1)[0]
           for ln in out.stdout.splitlines() if ln.startswith("##INFO=<ID=")]
    if not ids:
        die(f"no INFO fields found in {f}")
    return ",".join(f"gnomADg_{i}:=INFO/{i}" for i in ids)


def _annotate_build(ctx: Ctx) -> list[Command]:
    """The whole annotation half as one stage → annot/{key}.annotated.vcf.gz:

      1. normalize (split multiallelics + left-align) | VEP  — gene/consequence/HGVS/rsID from
         cache + ClinVar via --custom, all in the CSQ. Writes a temp VEP VCF.
      2. gnomAD overlay — for each chromosome in turn, bcftools annotate pulls ALL ~240 gnomAD
         INFO fields (prefixed gnomADg_) off the full per-chromosome file on the drive. Each pass
         touches only its chromosome and passes every other contig (incl. chrM + scaffolds)
         through untouched, so nothing is dropped and the header grows consistently. No merge,
         no concat, no slim file — the full gnomAD record lands in the VCF.

    With use_gnomad=false the VEP temp IS the output (ClinVar-only)."""
    cfg, t, s = ctx.cfg, ctx.threads, ctx.sample
    ref = ctx.rel("ref_fasta")
    raw = ctx.rel("raw_vcf")
    cache = str(ctx.layout.db / cfg["reference"]["vep_cache_dir"])
    clinvar = ctx.rel("clinvar")
    out = ctx.rel("annotated_vcf")
    asm = cfg["reference"]["vep_assembly"]
    vep_tmp = str(ctx.layout.work / f"{s.key}.vep.tmp.vcf.gz")
    # 1) normalize | VEP (cache + ClinVar as --custom → CSQ). --pick = one row/variant.
    vep_pipe = (
        f"bcftools norm -m -any -f {ref} -Ov {raw} | "
        f"{_vep_cmd(ctx)} --offline --cache --dir_cache {cache} --fasta {ref} "
        f"--assembly {asm} --format vcf --vcf --compress_output bgzip --force_overwrite "
        f"--no_stats --check_existing --hgvs --symbol --mane --canonical --pick --fork {t} "
        f"--custom file={clinvar},short_name=ClinVar,format=vcf,type=exact,coords=0,"
        f"fields=CLNSIG%CLNREVSTAT%CLNDN%ALLELEID -o {vep_tmp} && tabix -f -p vcf {vep_tmp}")
    cmds = [Command("normalize | VEP (cache + ClinVar) -> temp VCF", vep_pipe, monitor=None)]

    if not _use_gnomad(cfg):
        cmds.append(Command("finalize (ClinVar-only) annotated VCF",
                            f"mv {vep_tmp} {out} && mv {vep_tmp}.tbi {out}.tbi"))
        return cmds

    # 2) gnomAD overlay: sequential per-chromosome annotate, ping-ponging between two temps so at
    #    most two intermediates exist. CSTR copies all 240 INFO fields (prefixed gnomADg_).
    gdir, gfile = ctx.rel("gnomad_dir"), cfg["reference"]["gnomad_file"]
    spec = _gnomad_rename_spec(ctx)
    w = ctx.layout.work
    a, b = str(w / f"{s.key}.gnA.vcf.gz"), str(w / f"{s.key}.gnB.vcf.gz")
    gpat = gfile.replace("{chrom}", "$c")
    overlay = "\n".join([
        "set -e",
        f"CSTR='{spec}'",
        f'IN="{vep_tmp}"; OUTF="{a}"',
        f'for c in {" ".join(GNOMAD_CHROMS)}; do',
        '  echo "[gnomAD] $c" >&2',
        f'  bcftools annotate -a "{gdir}/{gpat}" -c "$CSTR" "$IN" -Oz -o "$OUTF"',
        '  tabix -f -p vcf "$OUTF"',   # bcftools annotate needs the next target indexed
        f'  if [ "$IN" != "{vep_tmp}" ]; then rm -f "$IN" "$IN.tbi"; fi',
        f'  if [ "$OUTF" = "{a}" ]; then IN="{a}"; OUTF="{b}"; else IN="{b}"; OUTF="{a}"; fi',
        "done",
        'echo "[gnomAD] finalize" >&2',
        f'mv "$IN" "{out}"',
        f'rm -f "{a}" "{b}" "{a}.tbi" "{b}.tbi" "{vep_tmp}" "{vep_tmp}.tbi"',
    ])
    cmds.append(Command("gnomAD per-chromosome overlay (all 240 fields) -> annotated VCF",
                        overlay, monitor="annotated_vcf"))
    cmds.append(Command("index annotated VCF", f"tabix -f -p vcf {out}"))
    return cmds


# ---- setup stage builds (macOS software install only) ----
def _setup_brew_bwa(ctx: Ctx) -> list[Command]:
    return [Command("brew install bwa (accuracy-run aligner)", "brew install bwa")]


def _setup_vep_software(ctx: Ctx) -> list[Command]:
    # VEP isn't brew-installable on Apple Silicon (bioconda has no arm64 build), so we build
    # from source. Gotchas baked in here from getting it working:
    #   • htslib's CRAM needs lzma.h → C_INCLUDE_PATH points at brew xz.
    #   • the built XS bundles record a dangling /usr/local libhts install-name →
    #     install_name_tool re-points them at the arm64 brew htslib.
    #   • VEP must then be invoked by ABSOLUTE path (system Perl is hardened).
    root = ctx.layout.root
    vd = ctx.cfg.get("tools", {}).get("vep_dir", "ensembl-vep")
    vep = root / vd
    rel = ctx.cfg["reference"]["vep_release"]
    prefix = ctx.cfg.get("tools", {}).get("homebrew_prefix", "/opt/homebrew")
    hts = f"{prefix}/lib/libhts.dylib"
    repoint = " && ".join(
        f"install_name_tool -change /usr/local/lib/libhts.2.dylib {hts} {vep}/{b}.bundle"
        for b in ("HTS", "Faidx"))
    return [
        Command("install brew xz (provides lzma.h)", "brew install xz"),
        Command(f"clone ensembl-vep release/{rel}",
                f"rm -rf {vep} && git clone --depth 1 -b release/{rel} "
                f"https://github.com/Ensembl/ensembl-vep.git {vep}"),
        Command("build VEP API + Bio::DB::HTS (INSTALL.pl)",
                f"cd {vep} && C_INCLUDE_PATH={prefix}/include LIBRARY_PATH={prefix}/lib "
                f"perl INSTALL.pl --AUTO a --NO_TEST --NO_UPDATE"),
        Command("re-point HTS/Faidx bundles at arm64 htslib", repoint),
        Command("smoke-test vep", f"perl {vep}/vep --help >/dev/null && echo VEP_OK"),
    ]


def _setup_brew_dv(ctx: Ctx) -> list[Command]:
    tap = ctx.cfg["deepvariant"]["brew_tap"]
    model = ctx.cfg["deepvariant"]["model_type"]
    # NOTE: tapping {tap} installs third-party code -- confirm you trust this source first.
    fix = ctx.layout.root / "fix_deepvariant.sh"
    return [
        Command(f"brew tap + install deepvariant ({tap})",
                f"brew tap {tap} && brew install deepvariant"),
        Command(f"download {model} model", f"deepvariant-download-model {model}"),
        # The brew formula's binaries are broken out of the box; this repairs them (see the script).
        Command("repair DeepVariant binaries (wrappers in ~/.deepvariant/bin)", f"bash {fix}"),
        Command("quicktest (expect PASSED)", "deepvariant-quicktest && echo DV_OK"),
    ]


# Reference DATA is not a wgs setup stage: the drive's download.sh fetches + preps every database
# (FASTA+faidx+index, normalized ClinVar, extracted VEP cache, gnomAD) into one directory, and the
# pipeline reads them in place (see `wgs db`). Only host SOFTWARE is installed here.


def _tool_present(*tools):
    return lambda ctx: all(shutil.which(t) for t in tools)


def _vep_software_ok(ctx: Ctx) -> bool:
    vd = ctx.cfg.get("tools", {}).get("vep_dir", "ensembl-vep")
    vep = ctx.layout.root / vd
    return (vep / "vep").is_file() and (vep / "HTS.bundle").is_file()


# macOS / Apple-Silicon host software (Homebrew). NOT reference data — that lives on the DB drive
# (`wgs db`). On Linux, install these tools however you like; wgs only needs them on PATH.
SETUP_STAGES: list[Stage] = [
    Stage("brew_bwa", "Install bwa — brew (macOS)", "setup", _const(), [],
          _setup_brew_bwa, est_runtime="~2 min", done_fn=_tool_present("bwa")),
    Stage("vep_software", "Build Ensembl VEP from source (macOS/Apple Silicon)", "setup",
          _const(), ["vep_bin"], _setup_vep_software, est_runtime="~15 min", free_gb_required=2,
          done_fn=_vep_software_ok),
    Stage("brew_dv", "Install DeepVariant Metal build — brew (macOS/Apple Silicon)", "setup",
          _const(), [], _setup_brew_dv, est_runtime="~5 min",
          done_fn=_tool_present("run_deepvariant")),
]

# The pipeline is two phases: ALIGNMENT (fastq → vcf) and ANNOTATION (vcf → annotated.vcf).
# `align` + `deepvariant` are the heavy, resumable alignment checkpoints; `annotate` is the whole
# annotation half in one pass → annot/<key>.annotated.vcf.gz, the deliverable.
PIPELINE_STAGES: list[Stage] = [
    Stage("align", "Align → sorted, dup-marked CRAM", "pipeline", _align_inputs, ["cram"],
          _align_build, est_runtime="~8-20 h", free_gb_required=55),
    Stage("deepvariant", "DeepVariant → VCF + gVCF", "pipeline",
          _const("cram", "ref_fasta"), ["raw_vcf", "gvcf"], _dv_build,
          est_runtime="~4-5 h", free_gb_required=30, interrupt_unsafe=True),
    Stage("annotate", "Normalize + VEP (ClinVar[+gnomAD]) → annotated VCF", "pipeline",
          lambda ctx: ["raw_vcf", "ref_fasta", "vep_bin", "vep_cache", "clinvar"]
          + (["gnomad_dir"] if _use_gnomad(ctx.cfg) else []),
          ["annotated_vcf"], _annotate_build, est_runtime="~2-3 h", free_gb_required=10),
]

ALL_STAGES = {s.id: s for s in SETUP_STAGES + PIPELINE_STAGES}
PIPELINE_ORDER = [s.id for s in PIPELINE_STAGES]


def plan_for_sample(sample: Sample) -> list[Stage]:
    """Ordered pipeline stages from the sample's entry point onward."""
    if sample.entry not in PIPELINE_ORDER:
        die(f"sample {sample.key}: unknown entry stage {sample.entry!r}")
    start = PIPELINE_ORDER.index(sample.entry)
    return [ALL_STAGES[i] for i in PIPELINE_ORDER[start:]]


# ── state computation ─────────────────────────────────────────────────────────
DONE, PENDING, BLOCKED, STALE, RUNNING = "DONE", "PENDING", "BLOCKED", "STALE", "RUNNING"


def meta_path(stage: Stage, sample: Optional[Sample], layout: Layout) -> Path:
    scope = sample.key if sample else "_setup"
    return layout.meta / f"{scope}.{stage.id}.json"


def lock_path(stage: Stage, sample: Optional[Sample], layout: Layout) -> Path:
    scope = sample.key if sample else "_setup"
    return layout.locks / f"{scope}.{stage.id}.lock"


def outputs_present(stage: Stage, ctx: Ctx) -> bool:
    return all(role_exists(r, ctx.sample, ctx.cfg, ctx.layout) for r in stage.outputs)


def missing_inputs(stage: Stage, ctx: Ctx) -> list[str]:
    return [r for r in stage.inputs(ctx)
            if not role_exists(r, ctx.sample, ctx.cfg, ctx.layout)]


def stage_state(stage: Stage, ctx: Ctx) -> tuple[str, list[str]]:
    layout = ctx.layout
    if lock_path(stage, ctx.sample, layout).exists():
        return RUNNING, []
    if stage.done_fn is not None:
        if stage.done_fn(ctx):
            return DONE, []
    else:
        if outputs_present(stage, ctx) and meta_path(stage, ctx.sample, layout).exists():
            return DONE, []
    miss = missing_inputs(stage, ctx)
    if miss:
        return BLOCKED, miss
    # ready to run — but distinguish a half-finished prior attempt
    if stage.done_fn is None and outputs_present(stage, ctx):
        return STALE, []
    return PENDING, []


# ── runner ────────────────────────────────────────────────────────────────────
def _human(n: float) -> str:
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if n < 1024:
            return f"{n:.1f}{unit}"
        n /= 1024
    return f"{n:.1f}PB"


def _hms(sec: float) -> str:
    sec = int(sec)
    return f"{sec // 3600:d}:{(sec % 3600) // 60:02d}:{sec % 60:02d}"


def _disk_free_gb(layout: Layout) -> float:
    return shutil.disk_usage(layout.root).free / 1e9


def run_one_command(cmd: Command, logf, monitor: Optional[Path], title: str) -> int:
    proc = subprocess.Popen(cmd.shell, shell=True, stdout=logf,
                            stderr=subprocess.PIPE, text=True, bufsize=1)
    last = {"line": ""}

    def reader():
        assert proc.stderr is not None
        for line in proc.stderr:
            logf.write(line)
            logf.flush()
            stripped = line.rstrip()
            if stripped:
                last["line"] = stripped[:160]

    t = threading.Thread(target=reader, daemon=True)
    t.start()

    start = time.time()
    prev_sz, prev_t = 0.0, start

    def snapshot() -> "Text | str":
        now = time.time()
        sz = monitor.stat().st_size if (monitor and monitor.exists()) else 0
        nonlocal prev_sz, prev_t
        rate = (sz - prev_sz) / max(now - prev_t, 1e-6)
        prev_sz, prev_t = sz, now
        size_str = f"{_human(sz)} (+{_human(max(rate, 0))}/s)" if monitor else "—"
        body = (f"elapsed {_hms(now - start)}   out {size_str}\n"
                f"{last['line']}")
        if _HAVE_RICH:
            return Panel(Text(body), title=cmd.desc, border_style="cyan")
        return f"[{title}] {body}"

    use_live = _HAVE_RICH and getattr(console, "is_terminal", False)
    if use_live:
        with Live(snapshot(), console=console, refresh_per_second=4) as live:
            while proc.poll() is None:
                time.sleep(0.5)
                live.update(snapshot())
            live.update(snapshot())
    else:
        # non-terminal (background / redirected to a log): periodic plain lines, no animation
        while proc.poll() is None:
            time.sleep(15)
            console.print(snapshot())
    t.join(timeout=2)
    return proc.returncode


def run_stage(stage: Stage, ctx: Ctx, *, dry_run: bool, force: bool) -> bool:
    sample, layout = ctx.sample, ctx.layout
    commands = stage.build(ctx)

    if dry_run:
        for c in commands:
            console.print(f"[dim]$ {c.shell}[/dim]")
        return True

    # disk preflight
    free = _disk_free_gb(layout)
    need = stage.free_gb_required + 10
    if free < need:
        console.print(f"[red]✗ disk preflight: {free:.0f} GB free < {need:.0f} GB needed "
                      f"for stage '{stage.id}'. Aborting.[/red]")
        return False

    layout.ensure_dirs()
    if force and not stage.shared_sink:   # never archive the shared mutable DB
        _archive_outputs(stage, ctx)

    if stage.interrupt_unsafe:
        scratch = layout.work / f"dv_{sample.key}"
        if scratch.exists():
            console.print(f"[yellow]clearing interrupt-unsafe scratch {scratch}[/yellow]")
            shutil.rmtree(scratch, ignore_errors=True)

    lock = lock_path(stage, sample, layout)
    if lock.exists():
        console.print(f"[red]✗ lock present ({lock}). Another run in progress? "
                      f"Remove it to override.[/red]")
        return False
    lock.write_text(str(os.getpid()))

    ts = time.strftime("%Y%m%d-%H%M%S")
    scope = sample.key if sample else "_setup"
    logfile = layout.logs / f"{scope}.{stage.id}.{ts}.log"
    started = time.time()
    try:
        with open(logfile, "a") as logf:
            logf.write(f"# stage={stage.id} sample={scope} started={ts}\n")
            for c in commands:
                logf.write(f"\n$ {c.shell}\n")
                logf.flush()
                mon = resolve(c.monitor, sample, ctx.cfg, layout).path if c.monitor else None
                rc = run_one_command(c, logf, mon, f"{scope}:{stage.id}")
                if rc != 0:
                    console.print(f"[red]✗ command failed (exit {rc}): {c.desc}[/red]")
                    console.print(f"[dim]  see {logfile}[/dim]")
                    return False
    finally:
        lock.unlink(missing_ok=True)

    # success: verify outputs then write the marker
    if stage.done_fn is None and not outputs_present(stage, ctx):
        console.print(f"[red]✗ stage '{stage.id}' finished but expected outputs are missing[/red]")
        return False
    elapsed = time.time() - started
    meta_path(stage, sample, layout).write_text(json.dumps({
        "stage": stage.id, "sample": scope, "finished": ts,
        "elapsed_sec": round(elapsed, 1), "commands": [c.shell for c in commands],
        "logfile": str(logfile),
    }, indent=2))
    console.print(f"[green]✓ {stage.id} done in {_hms(elapsed)}[/green]")
    return True


def _archive_outputs(stage: Stage, ctx: Ctx):
    ts = time.strftime("%Y%m%d-%H%M%S")
    for role in stage.outputs:
        r = resolve(role, ctx.sample, ctx.cfg, ctx.layout)
        for p in [r.path, *r.sidecars]:
            if p.exists():
                p.rename(p.with_name(p.name + f".bak-{ts}"))
    meta_path(stage, ctx.sample, ctx.layout).unlink(missing_ok=True)


# ── preflight checks (informational, shown in status) ─────────────────────────
def check_r2_synced(cfg: dict, layout: Layout) -> Optional[str]:
    """Return a warning string if any FASTQ looks mid-rsync, else None."""
    for s in cfg.get("samples", []):
        for key in ("r1", "r2"):
            if key not in s:
                continue
            p = layout.root / s[key]
            if not p.exists():
                return f"{p.name} not present yet (still syncing?)"
            # rsync temp files look like .<name>.<rand>
            tmp = list(p.parent.glob(f".{p.name}.*"))
            if tmp:
                return f"{p.name} appears mid-rsync (temp {tmp[0].name})"
    return None


# ── CLI ───────────────────────────────────────────────────────────────────────
def die(msg: str):
    console.print(f"[red]error: {msg}[/red]")
    sys.exit(1)


_STATE_STYLE = {DONE: "green", PENDING: "yellow", BLOCKED: "red",
                STALE: "yellow", RUNNING: "cyan"}


def _output_size(stage: Stage, ctx: Ctx) -> str:
    sizes = []
    for role in stage.outputs:
        r = resolve(role, ctx.sample, ctx.cfg, ctx.layout)
        if r.path.exists():
            sizes.append(_human(r.path.stat().st_size if r.path.is_file() else 0))
    return ", ".join(sizes) if sizes else "—"


def cmd_status(cfg: dict, layout: Layout, args):
    free = _disk_free_gb(layout)
    console.print(f"[bold]Disk free:[/bold] {free:.0f} GB    "
                  f"[bold]Config:[/bold] {CONFIG_PATH}")
    warn = check_r2_synced(cfg, layout)
    if warn:
        console.print(f"[yellow]⚠ {warn}[/yellow]")

    # setup stages (sample-independent)
    setup_ctx = Ctx(cfg, layout, None)
    _print_table("Setup", SETUP_STAGES, [(None, setup_ctx)], layout, cfg)

    samples = load_samples(cfg)
    if args.sample:
        samples = [find_sample(cfg, args.sample)]
    for s in samples:
        ctx = Ctx(cfg, layout, s)
        stages = plan_for_sample(s)
        _print_table(f"{s.name}  [{s.key}]", stages, [(s, ctx)] * len(stages),
                     layout, cfg, per_stage_ctx=True)


def _print_table(heading, stages, ctx_pairs, layout, cfg, per_stage_ctx=False):
    if _HAVE_RICH:
        table = Table(title=heading, title_justify="left", header_style="bold")
        for c in ("stage", "state", "output", "size", "est. runtime", "notes"):
            table.add_column(c)
    rows = []
    for i, stage in enumerate(stages):
        ctx = ctx_pairs[i][1] if per_stage_ctx else ctx_pairs[0][1]
        state, miss = stage_state(stage, ctx)
        note = ("waiting: " + ", ".join(miss)) if miss else ""
        size = _output_size(stage, ctx)
        style = _STATE_STYLE.get(state, "white")
        if _HAVE_RICH:
            table.add_row(stage.id, Text(state, style=style), stage.title,
                          size, stage.est_runtime, note)
        else:
            rows.append(f"  {stage.id:14} {state:8} {stage.title:38} {size:10} "
                        f"{stage.est_runtime:14} {note}")
    if _HAVE_RICH:
        console.print(table)
    else:
        console.print(f"\n== {heading} ==")
        for r in rows:
            console.print(r)


def _select_stages(stages: list[Stage], args) -> list[Stage]:
    if getattr(args, "only", None):
        sel = [s for s in stages if s.id == args.only]
        if not sel:
            die(f"stage '{args.only}' not in this plan: {[s.id for s in stages]}")
        return sel
    if getattr(args, "from_", None):
        ids = [s.id for s in stages]
        if args.from_ not in ids:
            die(f"stage '{args.from_}' not in this plan: {ids}")
        return stages[ids.index(args.from_):]
    return stages


def _prompt(stage: Stage, state: str) -> str:
    if not sys.stdin.isatty():
        return "y"
    ans = console_input(f"Run '{stage.id}' ({stage.title})? [y/N/a=all/q=quit] ")
    return ans.strip().lower() or "n"


def console_input(msg: str) -> str:
    try:
        return input(msg)
    except EOFError:
        return ""


def _run_plan(stages, ctx: Ctx, args, layout, cfg, label: str):
    assume_yes = args.yes
    for stage in stages:
        state, miss = stage_state(stage, ctx)
        if state == DONE and not args.force:
            console.print(f"[green]• {stage.id}: done — skip[/green]")
            continue
        if state == BLOCKED:
            if args.dry_run:
                console.print(f"[yellow]• {stage.id}: blocked (waiting on {', '.join(miss)}) "
                              f"— showing command anyway:[/yellow]")
                for c in stage.build(ctx):
                    console.print(f"[dim]$ {c.shell}[/dim]")
                continue
            console.print(f"[red]✗ {stage.id}: blocked — waiting on {', '.join(miss)}. "
                          f"Stopping.[/red]")
            return
        if state == RUNNING:
            console.print(f"[cyan]• {stage.id}: lock present (running elsewhere?) — skip[/cyan]")
            continue
        # pre-step panel
        free = _disk_free_gb(layout)
        commands = stage.build(ctx)
        body = (f"{stage.title}\nest runtime: {stage.est_runtime}   "
                f"needs ~{stage.free_gb_required} GB (free: {free:.0f} GB)\n\n"
                + "\n".join(f"$ {c.shell}" for c in commands))
        if _HAVE_RICH:
            console.print(Panel(body, title=f"{label} → {stage.id}", border_style="cyan"))
        else:
            console.print(f"\n--- {label} → {stage.id} ---\n{body}")
        if not assume_yes and not args.dry_run:
            ans = _prompt(stage, state)
            if ans == "q":
                console.print("quit.")
                return
            if ans == "a":
                assume_yes = True
            elif ans != "y":
                console.print(f"[dim]skipped {stage.id}[/dim]")
                continue
        ok = run_stage(stage, ctx, dry_run=args.dry_run, force=args.force)
        if not ok and not args.dry_run:
            console.print(f"[red]stopping: {stage.id} did not complete[/red]")
            return


def cmd_run(cfg: dict, layout: Layout, args):
    if not args.sample:
        die("run needs --sample KEY (see `wgs status` for keys)")
    sample = find_sample(cfg, args.sample)
    ctx = Ctx(cfg, layout, sample)
    stages = _select_stages(plan_for_sample(sample), args)
    _run_plan(stages, ctx, args, layout, cfg, sample.name)


def cmd_setup(cfg: dict, layout: Layout, args):
    ctx = Ctx(cfg, layout, None)
    stages = _select_stages(SETUP_STAGES, args)
    _run_plan(stages, ctx, args, layout, cfg, "setup")


def cmd_logs(cfg: dict, layout: Layout, args):
    scope = "_setup"
    if args.sample:
        scope = find_sample(cfg, args.sample).key
    logs = sorted(layout.logs.glob(f"{scope}.{args.id}.*.log"))
    if not logs:
        die(f"no logs for {scope}.{args.id}")
    console.print(f"[dim]{logs[-1]}[/dim]")
    console.print(logs[-1].read_text()[-4000:])


def cmd_db(cfg: dict, layout: Layout, args):
    """Show the reference-database root and whether each required file is present."""
    root = layout.db
    console.print(f"[bold]DB root:[/bold] {root}")
    if not root.exists():
        console.print(f"[red]✗ not mounted/found — plug in the drive or pass --db PATH[/red]")
        console.print(f"[dim]  prepare a drive with: {root}/download.sh all[/dim]")
        return
    r = cfg["reference"]
    gnomad_probe = f"{r['gnomad_dir']}/{r['gnomad_file'].format(chrom='chr22')}"
    checks = [
        ("reference FASTA", r["fasta"]),
        ("  + faidx",       r["fasta"] + ".fai"),
        ("minimap2 index",  r["mmi"]),
        ("bwa index (opt)", r["bwa"]),
        ("VEP cache",       f"{r['vep_cache_dir']}/homo_sapiens/{r['vep_release']}_{r['vep_assembly']}"),
        ("ClinVar",         r["clinvar"]),
    ]
    if cfg["reference"].get("use_gnomad", True):
        checks.append(("gnomAD (chr22 probe)", gnomad_probe))
    if _HAVE_RICH:
        table = Table(title="reference databases", title_justify="left", header_style="bold")
        for c in ("role", "present", "size", "path"):
            table.add_column(c)
    for label, rel in checks:
        path = root / rel
        present = path.exists()
        size = _human(path.stat().st_size) if path.is_file() else ("dir" if present else "—")
        mark = "[green]✓[/green]" if present else "[red]✗[/red]"
        if _HAVE_RICH:
            table.add_row(label, mark, size, rel)
        else:
            console.print(f"  {'✓' if present else '✗'} {label:22} {size:8} {rel}")
    if _HAVE_RICH:
        console.print(table)


EPILOG = """\
examples:
  wgs status                          show setup + per-sample stage tables
  wgs db                              check the reference-database drive is present
  wgs run --sample Keoni.minimap2     run that sample's full plan (prompts per stage)
  wgs run --sample Jonathan -y        annotate-only, no prompts
  wgs run --sample Keoni.bwa --dry-run        print the commands without running
  wgs run --sample Jonathan --only annotate   re-run a single stage
  wgs run --sample Jonathan --from align      run from a stage to the end
  wgs run --sample Jonathan --only annotate --force   redo a done stage (archives old output)
  wgs --db /Volumes/Drive2/db run --sample Jonathan   point at a different DB drive
  wgs logs annotate --sample Jonathan         tail the last log for a stage
  wgs setup                           install host tools (macOS/Homebrew only)

The pipeline is two phases: fastq ─align─► CRAM ─DeepVariant─► VCF ─annotate─► annotated.vcf.gz.
Reference databases live on a drive prepared by its download.sh; wgs reads them in place.
"""


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="wgs",
        description="WGS interpretation pipeline: align, call variants, and annotate to "
                    "an agent-ready VCF. Resumable, immutable stages driven by config.toml.",
        epilog=EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument("--db", metavar="PATH",
                   help="reference-database root (overrides [db].root in config.toml)")
    sub = p.add_subparsers(dest="cmd", metavar="<command>")

    def add_run_flags(sp):
        sp.add_argument("--sample", metavar="KEY", help="sample key (see `wgs status`)")
        sp.add_argument("--only", metavar="ID", help="run just this one stage")
        sp.add_argument("--from", dest="from_", metavar="ID", help="run from this stage onward")
        sp.add_argument("--yes", "-y", action="store_true", help="don't prompt before each stage")
        sp.add_argument("--dry-run", action="store_true", help="print commands, run nothing")
        sp.add_argument("--force", action="store_true",
                        help="redo done stages (existing outputs archived to .bak-<ts>)")

    sub.add_parser("status", help="show stage state for setup and every sample") \
        .add_argument("--sample", metavar="KEY", help="limit to one sample")
    add_run_flags(sub.add_parser("run", help="run a sample's pipeline (align/call/annotate)"))
    add_run_flags(sub.add_parser("setup", help="install host tools — macOS/Homebrew only"))
    sub.add_parser("db", help="check the reference-database drive is mounted and complete")
    lg = sub.add_parser("logs", help="print the most recent log for a stage")
    lg.add_argument("id", help="stage id, e.g. annotate")
    lg.add_argument("--sample", metavar="KEY", help="sample key (omit for setup logs)")
    return p


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    if not args.cmd:
        parser.print_help()
        return
    cfg = load_config()
    if args.db:
        cfg.setdefault("db", {})["root"] = args.db
    layout = Layout(cfg)
    {
        "status": cmd_status, "run": cmd_run, "setup": cmd_setup,
        "db": cmd_db, "logs": cmd_logs,
    }[args.cmd](cfg, layout, args)


if __name__ == "__main__":
    main()
