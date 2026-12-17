#!/usr/bin/env python3
"""
CAT (Comparative Annotation Toolkit) Snakemake Pipeline
A comprehensive pipeline for comparative genomic annotation using multiple approaches.
"""

import os
import shlex
import sys
from pathlib import Path

# Load configuration. No default configfile is hardcoded on purpose: pass your own
# with `--configfile <file>` (e.g. input.yaml or panprimates.yaml). Hardcoding a
# default caused CLI configs to be deep-MERGED on top of it, leaking stale keys
# (e.g. another run's stringtie_genomes / transcriptomic_data) into your run.
if not config:
    raise SystemExit(
        "No configuration loaded. Pass one with:  "
        "snakemake --configfile <your_config.yaml> ...\n"
        "(e.g. --configfile input.yaml or --configfile panprimates.yaml)"
    )

# Validate configuration parameters up-front and fail fast with a single,
# aggregated, human-readable error listing everything that is wrong, rather
# than crashing deep inside a rule hours into a run.
def validate_config():
    """Validate the loaded config; raise ValueError listing all problems."""
    errors = []
    warnings = []

    # 1. Required keys must be present before any other check can run.
    required_config = ["work_dir", "hal", "annotation", "ref_genome", "genomes"]
    missing = [p for p in required_config if p not in config]
    if missing:
        raise ValueError(
            "CONFIG ERROR: missing required key(s): " + ", ".join(missing)
        )

    genomes = config["genomes"]
    if not isinstance(genomes, (list, tuple)) or len(genomes) == 0:
        raise ValueError("CONFIG ERROR: 'genomes' must be a non-empty list")
    gset = set(genomes)
    if config["ref_genome"] not in gset:
        warnings.append(
            f"ref_genome '{config['ref_genome']}' is not listed in 'genomes'; "
            "it will be added automatically"
        )

    # 2. Input files that the pipeline actually consumes must exist.
    file_checks = [("hal", config.get("hal")), ("annotation", config.get("annotation"))]
    # Protein set for miniprot/augMP: either a static protein_fasta, or a
    # protein_db block that builds one from UniProt reference proteomes. augMP
    # (part of the augustus path) needs one of the two.
    pdb = config.get("protein_db")
    if pdb is not None:
        if not isinstance(pdb, dict):
            errors.append("'protein_db' must be a mapping (species / taxa / clades / base_fasta / out)")
        else:
            if not (pdb.get("species") or pdb.get("taxa") or pdb.get("clades") or pdb.get("base_fasta")
                    or pdb.get("extra_fastas")):
                errors.append("'protein_db' must set at least one of species, taxa, clades, base_fasta, "
                              "or extra_fastas")
            if pdb.get("base_fasta"):
                file_checks.append(("protein_db.base_fasta", pdb["base_fasta"]))
            for ef in pdb.get("extra_fastas") or []:
                file_checks.append(("protein_db.extra_fastas", ef))
    elif config.get("protein_fasta"):
        file_checks.append(("protein_fasta", config["protein_fasta"]))
    elif config.get("augustus", False):
        errors.append("augustus is enabled (augMP aligns proteins with miniprot) but "
                      "neither 'protein_fasta' nor 'protein_db' is set")
    if config.get("augustus", False):
        for key in ("tm_cfg_path", "tmr_cfg_path", "minisplice_model", "minisplice_calibration"):
            if config.get(key):
                file_checks.append((key, config[key]))
        if config.get("augustus_pb", False) and config.get("pb_cfg_path"):
            file_checks.append(("pb_cfg_path", config["pb_cfg_path"]))
    for name, path in file_checks:
        if path and not Path(path).exists():
            errors.append(f"file for '{name}' not found: {path}")

    # 3. Genome subsets referenced elsewhere must be declared in 'genomes'.
    for key in ("rnaseq_genomes", "isoseq_genomes", "stringtie_genomes"):
        for g in (config.get(key) or []):
            if g not in gset:
                errors.append(f"'{key}' lists '{g}', which is not in 'genomes'")

    # 4. transcriptomic_data: entries should map to known genomes and its
    #    referenced BAM files must exist (they are required inputs to rules).
    #    Snakemake deep-merges configfiles, so an overlay `transcriptomic_data: {}`
    #    does not clear BAM lists. `validate_transcriptome_files: false` drops
    #    those paths before the existence check (protein-only remaps that reuse
    #    existing augPB/StringTie genePreds and do not read IsoSeq BAMs).
    if not config.get("validate_transcriptome_files", True):
        warnings.append(
            "validate_transcriptome_files is false; transcriptomic BAM paths "
            "will not be required"
        )
        config["transcriptomic_data"] = {}
    for g, streams in (config.get("transcriptomic_data") or {}).items():
        if g not in gset:
            warnings.append(f"transcriptomic_data has entry for unknown genome '{g}' (ignored)")
        for btype in ("bam", "intronbam", "isoseq_bam"):
            for bam in ((streams or {}).get(btype) or []):
                if not Path(bam).exists():
                    errors.append(f"transcriptomic_data[{g}].{btype} file not found: {bam}")

    # 5. execution_mode must be one we support ('auto' is resolved later).
    mode = config.get("execution_mode", "auto")
    if mode not in ("slurm", "sge", "local", "auto"):
        errors.append(f"execution_mode must be one of auto/slurm/sge/local, got '{mode}'")

    # 6. Ancestor annotation sanity.
    if config.get("annotate_ancestors", False):
        ancestor_modes = config.get("ancestor_modes") or []
        for m in ancestor_modes:
            if m not in ("transMap", "transMap_pairwise", "txTM", "augMP", "miniprot"):
                errors.append(
                    f"ancestor_modes contains unsupported mode '{m}' "
                    "(allowed: transMap, transMap_pairwise, txTM, augMP, miniprot)"
                )
            if m == "transMap_pairwise" and not config.get("transmap_pairwise", True):
                warnings.append(
                    "ancestor_modes lists 'transMap_pairwise' but "
                    "transmap_pairwise: false — pairwise will be skipped for "
                    "ancestors as well"
                )
        if "augMP" in ancestor_modes or "miniprot" in ancestor_modes:
            if not config.get("augustus", False):
                errors.append(
                    "ancestor_modes includes 'augMP'/'miniprot' but augustus is disabled; "
                    "both require the Augustus/miniprot path"
                )
        if "augMP" in ancestor_modes and "transMap" not in ancestor_modes:
            errors.append(
                "ancestor_modes includes 'augMP' which requires 'transMap' "
                "(Augustus MP uses the transMap PSL as alignment context)"
            )

    for w in warnings:
        print(f"CONFIG WARNING: {w}", file=sys.stderr)
    if errors:
        raise ValueError(
            "CONFIG ERROR: the configuration has "
            f"{len(errors)} problem(s):\n  - " + "\n  - ".join(errors)
        )

# Run validation
validate_config()

# Global variables - use consistent naming
WORK_DIR = Path(config["work_dir"])
TOIL_BASE_JOB_STORE_DIR = WORK_DIR / "toil_job_stores"

# Vendored UCSC/kent binaries (pslMapPostChain, transMapPslToGenePred, etc.) for cluster nodes
# where the submitter's conda PATH is minimal or incomplete.
try:
    CAT2_ROOT = Path(workflow.basedir)
except NameError:
    CAT2_ROOT = Path(config.get("cat2_root", ".")).resolve()
CAT2_STANDALONES = CAT2_ROOT / "standalones"

# Genome sets
ALL_GENOMES = config['genomes'].copy()
REF_GENOME = config['ref_genome']
if REF_GENOME not in ALL_GENOMES:
    ALL_GENOMES.append(REF_GENOME)
TARGET_GENOMES = [g for g in ALL_GENOMES if g != REF_GENOME]
RNASEQ_GENOMES = config.get("rnaseq_genomes", [])

# --- Reference annotation format -------------------------------------------------
# GENCODE-style GFF3 is read as is. A native Ensembl GFF3 (any species) is first
# normalised by rule normalize_reference_gff3; RefSeq/NCBI GFF3 must be converted
# once with programs/convert_refseq_gff3.
from cat.reference_gff3 import detect_format as _detect_ref_format
REF_GFF3_FORMAT = _detect_ref_format(config["annotation"]) if os.path.exists(config["annotation"]) else "gencode"
if REF_GFF3_FORMAT == "refseq":
    raise ValueError(
        f"annotation {config['annotation']} is an NCBI RefSeq GFF3. Convert it first:\n"
        f"  programs/convert_refseq_gff3 {config['annotation']} ref.cat.gff3 --assembly-report <GCF_..._assembly_report.txt>\n"
        "and set annotation: to the converted file.")
if REF_GFF3_FORMAT == "unknown":
    print(f"WARNING: could not recognise the layout of {config['annotation']}; using it as GENCODE-style GFF3",
          file=sys.stderr)
REF_ANNOTATION = (config["annotation"] if REF_GFF3_FORMAT in ("gencode", "unknown")
                  else str(WORK_DIR / f"reference/{REF_GENOME}.normalized.gff3"))
ISOSEQ_GENOMES = config.get("isoseq_genomes", [])
NON_RNASEQ_GENOMES = [g for g in TARGET_GENOMES if g not in RNASEQ_GENOMES]

# Conditional genome sets based on enabled modes
AUGUSTUS_GENOMES = TARGET_GENOMES if config.get("augustus", False) else []
AUGUSTUS_PB_GENOMES = [g for g in ISOSEQ_GENOMES if config.get("augustus_pb", False)]
STRG_GENOMES = [g for g in ISOSEQ_GENOMES if config.get("stringtie", False) and g in config.get("stringtie_genomes", TARGET_GENOMES)]

# --- Protein reference set for miniprot / augMP --------------------------------
# augMP aligns a protein database to every annotated genome with miniprot
# (target leaves when augustus is on, plus ancestors when augMP is in
# ancestor_modes). Using only reference (e.g. human) proteins means augMP can
# never find a gene that has no reference ortholog. A `protein_db:` block builds
# a broader, multi-species protein set from UniProt reference proteomes
# (scripts/build_protein_db.py); its output then becomes the miniprot input.
# Without that block the static `protein_fasta:` file is used directly.
# PROTEIN_FASTA is the single source of truth downstream.
_PROTEIN_DB_CFG = config.get("protein_db")
if _PROTEIN_DB_CFG:
    PROTEIN_FASTA = _PROTEIN_DB_CFG.get("out") or f"{config['work_dir']}/protein_db/protein_db.fa"
    BUILD_PROTEIN_DB = True
else:
    PROTEIN_FASTA = config.get("protein_fasta")
    BUILD_PROTEIN_DB = False
# Fall back to a placeholder path so rule definitions never receive a None input.
# This is only ever consumed by the augMP path, which validate_config guarantees
# has a real protein source; otherwise run_miniprot is not part of the DAG.
if not PROTEIN_FASTA:
    PROTEIN_FASTA = f"{config['work_dir']}/protein_db/protein_db.fa"

# Per-genome override: `protein_fasta_by_genome: {genome: fasta}`. Lets a clade
# poorly covered by the shared set (e.g. lemurs vs a haplorhine-heavy UniProt
# set) get extra close-relative proteins without changing -- and so without
# re-running miniprot for -- every other genome.
_PROTEIN_FASTA_BY_GENOME = config.get("protein_fasta_by_genome") or {}

# transMapPslToGenePred gap-fills target gaps up to 80 bp (50 coding) to absorb
# indels, which also fuses real short source introns. Re-open those that sit
# exactly on a source exon junction (cat/restore_source_introns.py).
def restore_introns_cmd(src_psl, mapped_psl, gp):
    if not cfg_bool(config.get("restore_source_introns", True)):
        return ""
    return (f"python -m cat.restore_source_introns --src-psl {src_psl} --mapped-psl {mapped_psl} "
            f"--gp {gp} --min-intron {config.get('restore_source_introns_min_intron', 30)}")


def protein_fasta_for(genome):
    return _PROTEIN_FASTA_BY_GENOME.get(genome, PROTEIN_FASTA)


# Per-genome close relatives for cat.evidence_rules: `close_relative_taxids:
# {genome: [taxid, ...]}` (protein DB header prefixes). Genomes listed here get
# evidence copies + protein_coding precision rules after annotate_novel_genes;
# others are unchanged. Exclude the genome's own species.
_CLOSE_RELATIVE_TAXIDS = config.get("close_relative_taxids") or {}


def close_taxids_for(genome):
    t = _CLOSE_RELATIVE_TAXIDS.get(genome) or []
    return ",".join(str(x) for x in (t if isinstance(t, (list, tuple)) else str(t).split(",")))

# Pipeline modes and constraints
VALID_MODES = ["transMap", "transMap_pairwise", "augTM", "augTMR", "augTM_pairwise", "augTMR_pairwise", "augMP", "miniprot", "txTM", "liftoff", "augPB", "strg"]
VALID_ALIGNMENT_MODES = ["transMap", "transMap_pairwise", "augTM", "augTMR", "augTM_pairwise", "augTMR_pairwise", "augMP", "txTM", "liftoff"]

# Active alignment modes (filtered based on config).
# transMap is always on; the BAM/minimap2-based pairwise path (transMap_pairwise
# and its Augustus refinements) is gated by `transmap_pairwise` (default true).
# Set that to false for highly diverged targets where pairwise chaining fails or
# is not useful — the DAG then skips minimap2_bam → bam_to_chain →
# transmap_pairwise_* → augTM/TMR_pairwise entirely.
#
# liftoff (external UCSC Liftoff) is OFF by default. Enable only when lifting
# annotations between assemblies of the *same species* (haplotypes / near-
# identical genomes). It is not a substitute for cross-species projection
# (use transMap / txTM / augMP for that).
TRANSMAP_PAIRWISE = bool(config.get("transmap_pairwise", True))
LIFTOFF = bool(config.get("liftoff", False))
ACTIVE_ALIGNMENT_MODES = ["transMap"]
if TRANSMAP_PAIRWISE:
    ACTIVE_ALIGNMENT_MODES.append("transMap_pairwise")
if config.get("augustus", False):
    ACTIVE_ALIGNMENT_MODES.append("augTM")
    if TRANSMAP_PAIRWISE:
        ACTIVE_ALIGNMENT_MODES.append("augTM_pairwise")
    if RNASEQ_GENOMES:
        ACTIVE_ALIGNMENT_MODES.append("augTMR")
        if TRANSMAP_PAIRWISE:
            ACTIVE_ALIGNMENT_MODES.append("augTMR_pairwise")
    ACTIVE_ALIGNMENT_MODES.append("augMP")  # Augustus MP mode
if config.get("txTM", False):
    ACTIVE_ALIGNMENT_MODES.append("txTM")
if LIFTOFF:
    ACTIVE_ALIGNMENT_MODES.append("liftoff")

# Ancestor genome annotation (internal Cactus HAL nodes).
# Alignment-only plus miniprot/augMP (no RNA-seq / Augustus PB / StringTie).
VALID_ANCESTOR_MODES = ["transMap", "transMap_pairwise", "txTM", "augMP", "miniprot"]
ANCESTOR_MODES_DEFAULT = [m for m in VALID_ANCESTOR_MODES
                          if TRANSMAP_PAIRWISE or m != "transMap_pairwise"]

def _genome_wc(genomes):
    return "|".join(genomes) if genomes else "never_match"

def _resolve_ancestor_genomes():
    if not config.get("annotate_ancestors", False):
        return []
    explicit = config.get("ancestor_genomes")
    if explicit:
        return list(explicit)
    from tools.hal import extract_ancestor_genomes
    target_set = list(set(config["genomes"] + [REF_GENOME]))
    return list(extract_ancestor_genomes(config["hal"], target_set))

ANCESTOR_GENOMES = _resolve_ancestor_genomes()
ANCESTOR_MODES = list(config.get("ancestor_modes", ANCESTOR_MODES_DEFAULT))
# Honour the global pairwise toggle for ancestors too (the BAM chain path is
# shared). Explicit ancestor_modes entries are dropped rather than erroring so a
# copied config with pairwise modes still works after flipping the switch.
if not TRANSMAP_PAIRWISE:
    ANCESTOR_MODES = [m for m in ANCESTOR_MODES if m != "transMap_pairwise"]
if ANCESTOR_GENOMES:
    invalid = [m for m in ANCESTOR_MODES if m not in VALID_ANCESTOR_MODES]
    if invalid:
        raise ValueError(
            f"Invalid ancestor_modes {invalid}; allowed: {', '.join(VALID_ANCESTOR_MODES)}"
        )
    from tools.hal import list_hal_genomes
    hal_genomes = set(list_hal_genomes(config["hal"]))
    missing = [g for g in ANCESTOR_GENOMES if g not in hal_genomes]
    if missing:
        raise ValueError(f"ancestor_genomes not found in HAL: {', '.join(missing)}")
    for g in ANCESTOR_GENOMES:
        if g not in ALL_GENOMES:
            ALL_GENOMES.append(g)

ANNOTATION_GENOMES = TARGET_GENOMES + ANCESTOR_GENOMES
ANCESTOR_ALIGNMENT_MODES = [m for m in ANCESTOR_MODES if m in VALID_ALIGNMENT_MODES]
ALL_ALIGNMENT_MODES = list(dict.fromkeys(ACTIVE_ALIGNMENT_MODES + ANCESTOR_ALIGNMENT_MODES))
TXTM_GENOMES = ([g for g in TARGET_GENOMES if config.get("txTM", False)] +
                [g for g in ANCESTOR_GENOMES if "txTM" in ANCESTOR_MODES])
LIFTOFF_GENOMES = TARGET_GENOMES if LIFTOFF else []
# miniprot / augMP: every Augustus leaf, plus ancestors when augMP is requested.
AUGMP_GENOMES = list(AUGUSTUS_GENOMES)
if ANCESTOR_GENOMES and ("augMP" in ANCESTOR_MODES or "miniprot" in ANCESTOR_MODES):
    for g in ANCESTOR_GENOMES:
        if g not in AUGMP_GENOMES:
            AUGMP_GENOMES.append(g)
ANNOTATION_GENOME_WC = _genome_wc(ANNOTATION_GENOMES)
TXTM_GENOME_WC = _genome_wc(TXTM_GENOMES)
LIFTOFF_GENOME_WC = _genome_wc(LIFTOFF_GENOMES)
# Per-mode genome wildcard patterns (reused across the Augustus rules).
AUGUSTUS_GENOME_WC = _genome_wc(AUGUSTUS_GENOMES)
AUGMP_GENOME_WC = _genome_wc(AUGMP_GENOMES)
RNASEQ_GENOME_WC = _genome_wc(RNASEQ_GENOMES)
AUGUSTUS_RNASEQ_GENOME_WC = _genome_wc([g for g in RNASEQ_GENOMES if g in AUGUSTUS_GENOMES])
AUGUSTUS_NON_RNASEQ_GENOME_WC = _genome_wc([g for g in NON_RNASEQ_GENOMES if g in AUGUSTUS_GENOMES])
AUGUSTUS_PB_GENOME_WC = _genome_wc(AUGUSTUS_PB_GENOMES)
STRG_GENOME_WC = _genome_wc(STRG_GENOMES)

# Drop bulky one-hop intermediates once their last consumer finishes. Expensive
# products (PAF, chains, filtered genePreds, consensus, miniprot hints) are kept
# so consensus / converter / filter reruns do not redo miniprot or Augustus. Set
# clean_intermediates: false to retain everything.
CLEAN_INTERMEDIATES = bool(config.get("clean_intermediates", True))

def maybe_temp(path):
    """Wrap ``path`` in ``temp()`` when clean_intermediates is on.

    Only use when every kept product of the producing rule stays as a
    non-temp output, or the whole rule is cheap given files we keep.
    Temping one output of an expensive multi-output rule whose other
    outputs must survive will rerun that whole rule when the temp file
    is later missing.
    """
    return temp(path) if CLEAN_INTERMEDIATES else path

# Wildcard constraints for validation
wildcard_constraints:
    genome = f"({'|'.join(TARGET_GENOMES)})",
    mode = f"({'|'.join(VALID_MODES)})",
    alignment_mode = f"({'|'.join([mode for mode in VALID_ALIGNMENT_MODES if mode != 'augTMR' or RNASEQ_GENOMES])})"

# Output file collections
consensus_files = []
for genome in ANNOTATION_GENOMES:
    consensus_files.extend([
        str(WORK_DIR / f"consensus_gene_set/{genome}_consensus.gp"),
        str(WORK_DIR / f"consensus_gene_set/{genome}_consensus.gp_info"), 
        str(WORK_DIR / f"consensus_gene_set/{genome}_consensus.gff3"),
        str(WORK_DIR / f"consensus_gene_set/{genome}_consensus.fasta"),
        str(WORK_DIR / f"consensus_gene_set/{genome}_consensus_protein.fasta")
    ])

# Helper functions for dynamic file generation
def mode_gp_paths(genome, work_dir=None):
    """Canonical genePred output path for every annotation mode.

    Single source of truth for the per-mode ``*.gp`` paths so the various
    consumers (alignment, consensus, single-mode lookup) stay in sync. Note
    that consensus deliberately overrides ``transMap_pairwise`` to the
    *unfiltered* GP; that divergence is applied explicitly at the call site.
    """
    wd = work_dir if work_dir is not None else config['work_dir']
    return {
        'transMap':           f"{wd}/transMap/{genome}_filtered.gp",
        'transMap_pairwise':  f"{wd}/transMap_pairwise/{genome}_filtered.gp",
        'augTM':              f"{wd}/augustus/{genome}_augTM.gp",
        'augTM_pairwise':     f"{wd}/augustus/{genome}_augTM_pairwise.gp",
        'augTMR':             f"{wd}/augustus/{genome}_augTMR.gp",
        'augTMR_pairwise':    f"{wd}/augustus/{genome}_augTMR_pairwise.gp",
        'augMP':              f"{wd}/augustus/{genome}_augMP.gp",
        'miniprot':           f"{wd}/miniprot/{genome}_miniprot_consensus.gp",
        'txTM':               f"{wd}/txTM/{genome}_txTM.gp",
        'liftoff':            f"{wd}/liftoff/{genome}_liftoff.gp",
        'augPB':              f"{wd}/augustus_pb/{genome}_augPB.gp",
        'strg':               f"{wd}/stringtie/{genome}_strg.gp",
    }

def get_stringtie_bams(wildcards):
    """Get BAM files for StringTie processing."""
    genome_config = config.get("transcriptomic_data", {}).get(wildcards.genome, {})
    sr_bams = genome_config.get("intronbam", []) or genome_config.get("bam", [])
    lr_bams = genome_config.get("isoseq_bam", [])
    return {"sr": sr_bams, "lr": lr_bams}

def get_gp_path_for_mode(mode, genome):
    """Get the genePred file path for a specific mode and genome."""
    path_map = {
        'transMap': WORK_DIR / f"transMap/{genome}_filtered.gp",
        'transMap_pairwise': WORK_DIR / f"transMap_pairwise/{genome}_filtered.gp",
        'augTM': WORK_DIR / f"augustus/{genome}_augTM.gp", 
        'augTMR': WORK_DIR / f"augustus/{genome}_augTMR.gp",
        'augTM_pairwise': WORK_DIR / f"augustus/{genome}_augTM_pairwise.gp",
        'augTMR_pairwise': WORK_DIR / f"augustus/{genome}_augTMR_pairwise.gp",
        'augMP': WORK_DIR / f"augustus/{genome}_augMP.gp",
        'miniprot': WORK_DIR / f"miniprot/{genome}_miniprot_consensus.gp",
        'txTM': WORK_DIR / f"txTM/{genome}_txTM.gp",
        'liftoff': WORK_DIR / f"liftoff/{genome}_liftoff.gp",
        'augPB': WORK_DIR / f"augustus_pb/{genome}_augPB.gp",
        'strg': WORK_DIR / f"stringtie/{genome}_strg.gp"
    }
    return str(path_map[mode])

def protein_refine_inputs(wildcards):
    """Consensus products plus miniprot PAF when augMP ran for this genome."""
    g = wildcards.genome
    wd = config["work_dir"]
    ins = {
        "gp": f"{wd}/consensus_gene_set/{g}_consensus.gp",
        "gp_info": f"{wd}/consensus_gene_set/{g}_consensus.gp_info",
        "gff3": f"{wd}/consensus_gene_set/{g}_consensus.gff3",
        "fasta": f"{wd}/consensus_gene_set/{g}_consensus.fasta",
        "protein_fasta": f"{wd}/consensus_gene_set/{g}_consensus_protein.fasta",
        "metrics_json": f"{wd}/consensus_gene_set/{g}_consensus.json",
        "genome_fa": f"{wd}/genome_files/{g}.fa",
        "ref_gp": f"{wd}/reference/{REF_GENOME}.gp",
        "ref_gp_attrs": f"{wd}/reference/{REF_GENOME}.gp_attrs",
        "query_fa": protein_fasta_for(g),
    }
    if PROTEIN_REFINE and g in AUGMP_GENOMES:
        ins["paf"] = f"{wd}/miniprot/{g}_miniprot.paf"
    return ins

# Rule execution order
ruleorder: prepare_reference_files > prepare_genome_files
ruleorder: augustus_run_tm_and_tmr > augustus_run_tm_only
ruleorder: augustus_run_tm_pairwise_and_tmr_pairwise > augustus_run_tm_pairwise_only
ruleorder: generate_hints > run_transcript_map

# ─── Execution mode ───────────────────────────────────────────────────────────
# `auto` (the default) detects the scheduler from the environment (sbatch ->
# slurm, qsub+$SGE_ROOT -> sge, otherwise local) so the pipeline runs on any
# system without editing config. Resolve it once here to a concrete backend so
# every rule and child script sees the same value.
from cat.scheduler import get_scheduler, resolve_execution_mode
EXECUTION_MODE = resolve_execution_mode(config.get("execution_mode", "auto"))
if EXECUTION_MODE not in ("slurm", "sge", "local"):
    raise ValueError(f"execution_mode must be 'slurm', 'sge', 'local', or 'auto', got '{EXECUTION_MODE}'")
IS_CLUSTER = (EXECUTION_MODE in ("slurm", "sge"))

SCHEDULER = get_scheduler(EXECUTION_MODE, config)

# ─── Resource resolution ──────────────────────────────────────────────────────
# Fallback defaults when a key is absent from config['slurm']['rules'][rule].
_RULE_DEFAULTS = {
    # mem/cpus/time: cluster job request (sbatch/qsub).
    # timeout_hours: controller poll timeout for run_or_submit (must be >= time).
    # controller_mem_gb / controller_time_h: Snakemake resources for the waiting
    # localrule on the controller (override when the waiter needs more headroom).
    "prepare_genome_files":      {"mem": "128G", "cpus": 64,  "time": "01:00:00", "timeout_hours": 4},
    "build_miniprot_index":      {"mem": "64G",  "cpus": 16,  "time": "01:00:00", "timeout_hours": 3},
    "prepare_reference_files":   {"mem": "64G",  "cpus": 2,   "time": "01:00:00", "timeout_hours": 3},
    "transmap_map_psl":          {"mem": "16G",  "cpus": 4,   "time": "01:00:00", "timeout_hours": 2},
    "transmap_unfiltered_gtf":   {"mem": "16G",  "cpus": 1,   "time": "01:00:00", "timeout_hours": 2},
    "minimap2_bam":              {"mem": "64G",  "cpus": 32,  "time": "12:00:00", "timeout_hours": 12},
    "bam_to_chain":              {"mem": "16G",  "cpus": 4,   "time": "01:00:00", "timeout_hours": 6},
    "transmap_pairwise_map_psl": {"mem": "16G",  "cpus": 4,   "time": "01:00:00", "timeout_hours": 2},
    "run_chaining_per_genome":   {"mem": "128G", "cpus": 64,  "time": "12:00:00", "timeout_hours": 24},
    "run_miniprot":              {"mem": "128G", "cpus": 64,  "time": "04:00:00", "timeout_hours": 12,
                                 "minisplice_parallel": True, "minisplice_cpus": 4, "minisplice_mem": "8G",
                                 "minisplice_time": "01:00:00", "minisplice_max_concurrent": 25,
                                 "minisplice_max_array_tasks": 80},
    "run_txTM":                  {"mem": "128G", "cpus": 64,  "time": "04:00:00", "timeout_hours": 12},
    "run_liftoff":            {"mem": "128G", "cpus": 64,  "time": "06:00:00", "timeout_hours": 8},
    "liftoff_process_outputs": {"mem": "8G", "cpus": 2, "time": "02:00:00"},
    "stringtie_merge":           {"mem": "16G",  "cpus": 8,   "time": "04:00:00", "timeout_hours": 6},
    "stringtie_sort":            {"mem": "64G",  "cpus": 16,  "time": "06:00:00", "timeout_hours": 8},
    "stringtie_run":             {"mem": "64G",  "cpus": 16,  "time": "12:00:00", "timeout_hours": 14},
    "stringtie_convert":         {"mem": "8G",   "cpus": 2,   "time": "02:00:00", "timeout_hours": 3},
    "stringtie_gp":              {"mem": "8G",   "cpus": 2,   "time": "02:00:00", "timeout_hours": 3},
    "generate_consensus":        {"mem": "256G", "cpus": 32,  "time": "12:00:00", "timeout_hours": 12},
    "protein_refine":            {"mem": "64G",  "cpus": 4,   "time": "12:00:00", "timeout_hours": 14},
    "annotate_novel_genes":      {"mem": "32G",  "cpus": 16,  "time": "02:00:00", "timeout_hours": 2},
    "generate_hints":            {"mem": "256G", "cpus": 128, "time": "12:00:00", "max_concurrent_jobs": 50,
                                 "controller_time_h": 4, "timeout_hours": 24},
    "align_transcripts":         {"mem": "32G",  "cpus": 1,   "time": "04:00:00", "max_concurrent_jobs": 200,
                                 "timeout_hours": 24, "chunk_size": 500, "controller_time_h": 24},
    "evaluate_transcripts":      {"mem": "16G",  "cpus": 1,   "time": "01:00:00", "max_concurrent_jobs": 20,
                                 "chunk_size": 500, "controller_mem_gb": 16, "controller_time_h": 24,
                                 "timeout_hours": 24},
    "find_denovo_parents":       {"mem": "32G",  "cpus": 1,   "time": "01:00:00", "max_concurrent_jobs": 20,
                                 "controller_time_h": 24, "timeout_hours": 24},
    # Augustus / PB wrappers wait on nested array jobs; tune worker resources via
    # slurm.rules.augustus_tm / augustus_pb. These keys are the controller waiter.
    "augustus_run_tm_and_tmr": {"controller_mem_gb": 4, "controller_time_h": 24, "timeout_hours": 48},
    "augustus_run_tm_only": {"controller_mem_gb": 4, "controller_time_h": 12, "timeout_hours": 24},
    "augustus_run_tm_pairwise_and_tmr_pairwise": {"controller_mem_gb": 4, "controller_time_h": 24, "timeout_hours": 48},
    "augustus_run_tm_pairwise_only": {"controller_mem_gb": 4, "controller_time_h": 12, "timeout_hours": 24},
    "augustus_run_mp": {"controller_mem_gb": 32, "controller_time_h": 12, "timeout_hours": 24},
    "run_augustus_pb": {"controller_mem_gb": 4, "controller_time_h": 12, "timeout_hours": 24},
    "build_protein_db": {"controller_mem_gb": 4, "controller_time_h": 6, "timeout_hours": 6},
    "fix_augmp_gene_names": {"controller_mem_gb": 4, "controller_time_h": 1, "timeout_hours": 1},
    # Localrules / light steps (cpus unused unless the rule calls job_cpus).
    "setup_pipeline_directories": {"mem": "2G", "cpus": 1, "controller_mem_gb": 2},
    "init_target_genome_database": {"mem": "1G", "cpus": 1, "controller_mem_gb": 1},
    "transmap_filter": {"mem": "8G", "cpus": 1, "controller_mem_gb": 8},
    "transmap_evaluate": {"mem": "8G", "cpus": 1, "controller_mem_gb": 8},
    "transmap_pairwise_filter": {"mem": "8G", "cpus": 1, "controller_mem_gb": 8},
    "build_db": {"mem": "16G", "cpus": 1, "controller_mem_gb": 16},
    "augustus_extract_coding_gp": {"mem": "2G", "cpus": 1, "controller_mem_gb": 2},
    "augustus_extract_coding_gp_pairwise": {"mem": "2G", "cpus": 1, "controller_mem_gb": 2},
    "augustus_convert_tm_gtf_to_gp": {"mem": "16G", "cpus": 1, "controller_mem_gb": 16},
    "augustus_convert_tmr_gtf_to_gp": {"mem": "16G", "cpus": 1, "controller_mem_gb": 16},
    "augustus_convert_tm_pairwise_gtf_to_gp": {"mem": "16G", "cpus": 1, "controller_mem_gb": 16},
    "augustus_convert_tmr_pairwise_gtf_to_gp": {"mem": "16G", "cpus": 1, "controller_mem_gb": 16},
    "augustus_convert_mp_gtf_to_gp": {"mem": "16G", "cpus": 1, "controller_mem_gb": 16},
    "miniprot_paf_to_genepred": {"mem": "8G", "cpus": 1, "controller_mem_gb": 8},
    "miniprot_gp_to_hints": {"mem": "16G", "cpus": 1, "controller_mem_gb": 16},
    "aggregate_evaluations": {"mem": "128G", "cpus": 1, "controller_mem_gb": 128},
    "generate_plots": {"mem": "16G", "cpus": 1, "controller_mem_gb": 16},
    "gene_family_report": {"mem": "16G", "cpus": 1, "controller_mem_gb": 16},
    "finish_pipeline": {"mem": "1G", "cpus": 1, "controller_mem_gb": 1},
    "cleanup_logs_and_done_files": {"mem": "1G", "cpus": 1, "controller_mem_gb": 1},
}

_LOCAL_DEFAULTS = {
    "prepare_genome_files":    {"threads": 64,  "mem_gb": 128, "time_h": 4},
    "build_miniprot_index":    {"threads": 16,  "mem_gb": 64,  "time_h": 2},
    "prepare_reference_files": {"threads": 2,   "mem_gb": 64,  "time_h": 2},
    "transmap_map_psl":        {"threads": 4,   "mem_gb": 16,  "time_h": 2},
    "transmap_unfiltered_gtf": {"threads": 1,   "mem_gb": 16,  "time_h": 1},
    "minimap2_bam":            {"threads": 32,  "mem_gb": 64,  "time_h": 12},
    "bam_to_chain":            {"threads": 4,   "mem_gb": 16,  "time_h": 2},
    "transmap_pairwise_map_psl": {"threads": 4, "mem_gb": 16,  "time_h": 2},
    "run_chaining_per_genome": {"threads": 64,  "mem_gb": 128, "time_h": 24},
    "run_miniprot":            {"threads": 64,  "mem_gb": 128, "time_h": 4,
                                 "minisplice_parallel": True, "minisplice_cpus": 4, "minisplice_max_jobs": 8},
    "run_txTM":             {"threads": 64,  "mem_gb": 128, "time_h": 8},
    "run_liftoff":          {"threads": 64,  "mem_gb": 128, "time_h": 8},
    "liftoff_process_outputs": {"threads": 2, "mem_gb": 8, "time_h": 2},
    "stringtie_merge":         {"threads": 8,   "mem_gb": 16,  "time_h": 4},
    "stringtie_sort":          {"threads": 16,  "mem_gb": 64,  "time_h": 6},
    "stringtie_run":           {"threads": 16,  "mem_gb": 64,  "time_h": 12},
    "stringtie_convert":       {"threads": 2,   "mem_gb": 8,   "time_h": 2},
    "stringtie_gp":            {"threads": 2,   "mem_gb": 8,   "time_h": 2},
    "generate_consensus":      {"threads": 32,  "mem_gb": 128, "time_h": 12},
    "protein_refine":          {"threads": 4,   "mem_gb": 64,  "time_h": 12},
    "annotate_novel_genes":    {"threads": 16,  "mem_gb": 32,  "time_h": 2},
    "generate_hints":          {"threads": 128, "mem_gb": 256, "time_h": 12},
    "align_transcripts":       {"threads": 64,  "mem_gb": 128, "time_h": 24},
    "evaluate_transcripts":    {"threads": 4,   "mem_gb": 16,  "time_h": 24},
    "find_denovo_parents":               {"threads": 4,  "mem_gb": 32,  "time_h": 24},
    "augustus_run_tm_and_tmr":           {"threads": 64, "mem_gb": 128, "time_h": 48},
    "augustus_run_tm_only":              {"threads": 64, "mem_gb": 128, "time_h": 24},
    "augustus_run_tm_pairwise_and_tmr_pairwise": {"threads": 64, "mem_gb": 128, "time_h": 48},
    "augustus_run_tm_pairwise_only":     {"threads": 64, "mem_gb": 128, "time_h": 24},
    "augustus_run_mp":                   {"threads": 64, "mem_gb": 128, "time_h": 24},
    "run_augustus_pb":                   {"threads": 64, "mem_gb": 128, "time_h": 24},
}

def get_res(rule_name, key, default=None):
    """Return a resource value for a rule. Config overrides built-in defaults.

    If *default* is provided and the key is absent from both config and
    ``_RULE_DEFAULTS``, return *default* instead of raising.
    """
    cfg = config.get("slurm", {}).get("rules", {}).get(rule_name, {})
    if key in cfg:
        return cfg[key]
    rule_defs = _RULE_DEFAULTS.get(rule_name, {})
    if key in rule_defs:
        return rule_defs[key]
    if default is not None:
        return default
    raise KeyError(f"No resource '{key}' configured for rule '{rule_name}'")

def get_local_res(rule_name, key):
    """Return local-mode resource for Snakemake scheduling (threads/mem_gb/time_h)."""
    cfg = config.get("local", {}).get("rules", {}).get(rule_name, {})
    if key in cfg:
        return cfg[key]
    return _LOCAL_DEFAULTS.get(rule_name, {}).get(key, 1)

def job_cpus(rule_name, threads):
    """Thread count for tool flags inside scripts run via run_or_submit.

    Cluster jobs use the SLURM/SGE ``cpus`` request (matches the job header).
    Local jobs use the Snakemake-allocated ``threads`` (already capped by
    ``--cores``), not the cluster default (often 32/64).
    """
    if IS_CLUSTER:
        return int(get_res(rule_name, "cpus"))
    return max(1, int(threads))

def timeout_s(rule_name):
    """Controller poll timeout (seconds) for run_or_submit / wait loops."""
    return int(float(get_res(rule_name, "timeout_hours", 1)) * 3600)

def _mem_to_gb(mem):
    """Parse a mem string like '16G' / '512M' / 16 into integer GB (ceil)."""
    if mem is None:
        return None
    if isinstance(mem, (int, float)):
        return max(1, int(mem))
    s = str(mem).strip().upper()
    if s.endswith("G"):
        return max(1, int(float(s[:-1])))
    if s.endswith("M"):
        return max(1, int((float(s[:-1]) + 1023) // 1024))
    return max(1, int(float(s)))

def snk_mem_gb(rule_name):
    """Snakemake resources.mem_gb for local work or the cluster controller waiter.

    Tunable via ``slurm.rules.<rule>.controller_mem_gb``, else
    ``slurm.rules.<rule>.mem``, else ``local.rules.<rule>.mem_gb``.
    """
    if not IS_CLUSTER:
        cfg = config.get("local", {}).get("rules", {}).get(rule_name, {})
        if "mem_gb" in cfg:
            return int(cfg["mem_gb"])
        mem = get_res(rule_name, "mem", None)
        gb = _mem_to_gb(mem)
        if gb is not None:
            return gb
        return int(get_local_res(rule_name, "mem_gb"))
    cfg = config.get("slurm", {}).get("rules", {}).get(rule_name, {})
    if "controller_mem_gb" in cfg or "controller_mem_gb" in _RULE_DEFAULTS.get(rule_name, {}):
        return int(get_res(rule_name, "controller_mem_gb"))
    gb = _mem_to_gb(get_res(rule_name, "mem", None))
    return gb if gb is not None else 1

def snk_time_h(rule_name):
    """Snakemake resources.time_h for local work or the cluster controller waiter."""
    if not IS_CLUSTER:
        return get_local_res(rule_name, "time_h")
    # Prefer explicit controller_time_h; else mirror timeout_hours; else 1.
    cfg = config.get("slurm", {}).get("rules", {}).get(rule_name, {})
    if "controller_time_h" in cfg or "controller_time_h" in _RULE_DEFAULTS.get(rule_name, {}):
        return int(get_res(rule_name, "controller_time_h"))
    return int(get_res(rule_name, "timeout_hours", 1))

# ─── miniprot mapping sensitivity ─────────────────────────────────────────────
# Defaults are deliberately more permissive than miniprot's own defaults so the
# augMP path recovers more paralogous / divergent gene copies. Every knob can be
# overridden under config['miniprot']; the converter (convert_miniprot_to_genepred.py)
# keeps each PAF row with its real metrics so downstream consensus filtering stays
# honest. miniprot defaults shown in brackets for reference.
_MINIPROT_MAP_DEFAULTS = {
    "splice_model":        2,        # -j  vertebrate/insect splice model            [1]
    "max_intron":          "200k",   # explicit -G; "auto" => -I (~7.5 kb on primate chroms, splits KRAB-ZF)
    "min_secondary_ratio": 0.2,      # -p  min secondary-to-primary score ratio      [0.7]
    "max_secondary":       100,      # -N  consider at most N secondary alignments   [30]
    "out_n":               100,      # --outn  max alignments emitted per query       [1000]
    "out_s":               0.5,      # --outs  emit if score >= this * bestScore      [0.99]
    "out_c":               0.1,      # --outc  emit if this fraction of query aligned [0.1]
    "extra_flags":         "",       # escape hatch for any additional miniprot flags
}

# ─── high-recall preset ───────────────────────────────────────────────────────
# Opt-in (config['high_recall']: true). When enabled, the recall-limiting gates
# across every mode are loosened in one place so fewer genes are dropped, at the
# expense of precision / more false positives. When disabled (default) behaviour
# is unchanged. These overrides take precedence over per-key config values, since
# the whole point of the preset is to relax them; leave high_recall off and set
# individual keys if you want fine-grained control instead.
HIGH_RECALL = bool(config.get("high_recall", False))
PROTEIN_REFINE = bool(config.get("protein_refine", True))
_HIGH_RECALL_OVERRIDES = {
    # transMap filtering (filter_transmap.py)
    "tm_global_near_best":              0.30,   # keep alignments within 30% of best (vs 0.1)
    "tm_filter_overlapping":            False,  # do not collapse overlapping paralogous genes
    "tm_min_cover":                     0.0,    # pslCDnaFilter -minCover
    "tm_min_span":                      0.0,    # pslCDnaFilter -minSpan
    "tm_max_ref_span":                  5,      # drop tandem-array fusions (TSPY 30× parent)
    "tm_paralog_rescue_min_coverage":  0.20,    # rescue paralog-collapse victims down to 20% cov
    # txTM consensus gating
    "txTM_min_coverage":                0.0,
    "txTM_strict_metrics":              False,
    "txTM_min_coverage_no_transmap":    0,
    "txTM_strict_metrics_no_transmap":  False,
    "txTM_transmap_anchor_overlap":     0.0,
    "rescue_min_txTM_coverage":         0,
    "rescue_min_txTM_coverage_noncoding": 0,
    "min_nc_len_ratio_txTM_only_rescue": 0.0,
    # augMP consensus gating
    "augMP_min_coverage_no_anchor":     0,
    "augMP_strict_metrics_no_anchor":   False,
    # augMP pre-consensus redundancy filter (filter_augMP.py): loosen the
    # per-locus backstop so recall-mode keeps more paralogs in dense arrays.
    # (Structure/locus de-dup itself never drops a distinct copy.)
    "augMP_filter_max_models_per_locus": 60,
    # generic consensus gates
    "min_pc_len_ratio_vs_reference":    0.0,
    "min_pc_len_ratio_txTM_only_rescue": 0.0,
    "cnv_score_similarity":             0.0,
    "consensus_fragment_max_coverage":  0.0,    # 0 disables fragment reclassification
    "consensus_fragment_max_identity":  0.0,
    # protein-only novel genes (augMP models with no reference transcript)
    "keep_protein_only_novel":          True,   # retain + cleanly label lineage-specific protein-only genes
    "protein_novel_min_exons":          1,      # keep single-exon novel too (recall over precision)
    "protein_novel_min_cds_aa":         0,      # no minimum ORF length
    "protein_novel_min_coverage":       0.0,    # no extra coverage gate
    "protein_novel_min_identity":       0.0,    # no extra identity gate
    "protein_novel_keep_overlapping":   True,   # keep novel overlapping projected features too
    "protein_novel_as_coding":          True,   # label protein-only novels as protein_coding
    "rescue_augMP_novels":              True,   # keep UniProt-only empty-locus recoveries
    # Raw miniprot models in consensus (augMP can collapse real multi-exon loci).
    "consensus_miniprot":               True,
    "miniprot_consensus_min_coverage":  0.80,
    "miniprot_consensus_min_identity":  0.80,
    # expressed non-coding -> protein_coding rescue (recall). On by default; in
    # high_recall also allow single-exon and shorter ORFs to maximise recovery.
    "rescue_expressed_noncoding_to_pc": True,
    "rescue_expressed_allow_single_exon": True,
    "rescue_expressed_min_cds_aa":      50,
    # consensus postprocess (kept on, but its low-support drop rule is disabled)
    "postprocess_low_support_fraction": 0.0,
    # denovo (augPB / strg)
    "denovo_allow_unsupported":         True,
}

def cfg_bool(value):
    """Config booleans from YAML or ``--config`` (which passes ``false`` as a string)."""
    if isinstance(value, str):
        return value.strip().lower() not in ("false", "no", "0", "off", "")
    return bool(value)


def rcfg(key, default):
    """Recall-aware ``config.get``: honours the high_recall preset overrides."""
    if HIGH_RECALL and key in _HIGH_RECALL_OVERRIDES:
        return _HIGH_RECALL_OVERRIDES[key]
    return config.get(key, default)

def get_miniprot_opt(key):
    """Return a miniprot mapping option, config override first then default."""
    return config.get("miniprot", {}).get(key, _MINIPROT_MAP_DEFAULTS[key])

def build_miniprot_map_flags(cpus):
    """Assemble the shared miniprot mapping flags (used for both PAF and GTF passes).

    Excludes ``--spsc``/``--gtf``/index/query, which the caller appends.
    """
    max_intron = str(get_miniprot_opt("max_intron")).lower()
    intron_flag = "-I" if max_intron in ("auto", "i", "") else f"-G{max_intron}"
    flags = [
        intron_flag,
        "-u",
        f"-t{cpus}",
        f"-j{get_miniprot_opt('splice_model')}",
        f"-p{get_miniprot_opt('min_secondary_ratio')}",
        f"-N{get_miniprot_opt('max_secondary')}",
        f"--outn={get_miniprot_opt('out_n')}",
        f"--outs={get_miniprot_opt('out_s')}",
        f"--outc={get_miniprot_opt('out_c')}",
    ]
    extra = str(get_miniprot_opt("extra_flags")).strip()
    if extra:
        flags.append(extra)
    return " ".join(flags)

def _slurm_partition(rule_name=None):
    """Return queue/partition for cluster jobs.

    Prefer per-rule / global ``slurm.partition``. On SGE, when that is empty,
    fall back to ``cluster.sge.queue`` so ``--slurm_partition`` / ``--partition``
    still get a real queue name (and a non-empty CLI value).
    """
    if rule_name:
        r = config.get("slurm", {}).get("rules", {}).get(rule_name, {})
        if "partition" in r and r["partition"] not in (None, ""):
            return r["partition"]
    part = config.get("slurm", {}).get("partition", "") or ""
    if part:
        return part
    if EXECUTION_MODE == "sge":
        return (config.get("cluster", {}) or {}).get("sge", {}).get("queue", "") or ""
    return ""

def _slurm_exclude():
    return config.get("slurm", {}).get("exclude_nodes", "")

def _aug_slurm_args(rule_key):
    """Build cluster CLI args for augustus_parallel.py / augustus_pb_parallel.py.

    Empty optional string values are omitted (not emitted as bare flags). That
    matters when these args are later shell-joined: ``--foo `` with an empty
    expansion becomes ``--foo`` and argparse raises "expected one argument".
    """
    cfg = config.get("slurm", {}).get("rules", {}).get(rule_key, {})
    exclude = _slurm_exclude()
    arg_map = {
        "preprocessing_partition": "--slurm_partition",
        "jobs_partition":          "--slurm_jobs_partition",
        "transcripts_partition":   "--slurm_transcripts_partition",
        "hints_mem":               "--slurm_hints_mem",
        "jobs_mem":                "--slurm_jobs_mem",
        "transcripts_mem":         "--slurm_transcripts_mem",
        "setup_mem":               "--slurm_setup_mem",
        "setup_time":              "--slurm_setup_time",
        "hints_time":              "--slurm_hints_time",
        "jobs_time":               "--slurm_jobs_time",
        "transcripts_time":        "--slurm_transcripts_time",
        "hints_concurrency":       "--slurm_hints_concurrency",
        "jobs_concurrency":        "--slurm_jobs_concurrency",
        "transcripts_concurrency": "--slurm_transcripts_concurrency",
    }
    # augustus_pb_parallel.py doesn't have a transcripts stage; strip those keys.
    if rule_key == "augustus_pb":
        arg_map = {k: v for k, v in arg_map.items() if not k.startswith("transcripts_")}
    partition_keys = {
        "preprocessing_partition", "jobs_partition", "transcripts_partition",
    }
    sge_queue = ""
    if EXECUTION_MODE == "sge":
        sge_queue = (config.get("cluster", {}) or {}).get("sge", {}).get("queue", "") or ""
    args = []
    for cfg_key, arg_name in arg_map.items():
        if cfg_key not in cfg:
            continue
        val = str(cfg[cfg_key])
        if cfg_key in partition_keys:
            if not val:
                # Empty per-stage partition must still inherit slurm.partition
                # (mustard default `short` is MaxTime=1h; setup/hints request 4–12h).
                val = _slurm_partition(rule_key) or sge_queue
            if not val:
                continue  # omit; CLI default is ""
        elif not val:
            continue  # omit empty optional strings (e.g. setup_mem -> inherit jobs_mem)
        args += [arg_name, val]
    if exclude:
        args += ["--slurm_exclude_nodes", exclude]
    args += ["--execution_mode", EXECUTION_MODE]
    module_load = config.get("slurm", {}).get("module_load", "") or ""
    if module_load:
        args += ["--module_load", module_load]
    sge_cfg = (config.get("cluster", {}) or {}).get("sge", {}) or {}
    if sge_cfg.get("parallel_env"):
        args += ["--sge_parallel_env", str(sge_cfg["parallel_env"])]
    if sge_cfg.get("memory_flag"):
        args += ["--sge_memory_flag", str(sge_cfg["memory_flag"])]
    return args

def _shell_join(cmd):
    """Shell-safe argv join (keeps empty values as '' so argparse never sees bare flags)."""
    return shlex.join(str(x) for x in cmd)

def _slurm_module():
    return config.get("slurm", {}).get("module_load", "")

def run_augustus_parallel(*, input, output, params, wildcards, log_path,
                          genome_work_dir, with_tmr, threads=1):
    """Shared driver for the augTM / augTMR (and their pairwise) ``run:`` blocks.

    Builds and executes the ``augustus_parallel.py`` command, cleans up the
    per-genome temp dir, and touches the done markers. ``with_tmr`` toggles the
    RNA-seq (TMR) arguments and the extra done file. ``threads`` caps local
    multiprocessing to the Snakemake allocation.
    """
    os.makedirs(genome_work_dir, exist_ok=True)

    cmd = [
        "python", "-m", "cat.augustus_parallel",
        "--genome_fasta", input.fasta,
        "--coding_gp", input.coding_gp,
        "--filtered_tm_psl", input.filtered_tm_psl,
        "--ref_psl", input.ref_psl,
        "--annotation_gp", input.annotation_gp,
        "--tm_cfg", params.tm_cfg,
        "--genome", wildcards.genome,
        "--augustus_species", params.species,
        "--utr", str(params.utr),
        "--augustus_tm_gtf", output.tm_gtf,
        "--num_cpus", str(max(1, int(threads))),
    ]
    if with_tmr:
        cmd += [
            "--augustus_tmr_gtf", output.tmr_gtf,
            "--augustus_hints_db", input.hints_db,
            "--tmr_cfg", params.tmr_cfg,
        ]
    cmd += ["--work_dir", genome_work_dir]
    cmd += (["--no_slurm_preprocessing", "--no_slurm_transcripts", "--no_slurm_jobs",
             "--execution_mode", "local"]
            if not IS_CLUSTER else _aug_slurm_args("augustus_tm"))

    # try/finally so the (potentially large) per-genome temp dir is always removed,
    # even when Augustus fails — otherwise failed/retried jobs leak temp dirs.
    try:
        shell(_shell_join(cmd) + f" > {log_path} 2>&1")
    finally:
        if os.path.exists(genome_work_dir):
            shell(f"rm -rf {genome_work_dir}")

    done_files = [output.tm_gtf_done] + ([output.tmr_gtf_done] if with_tmr else [])
    shell("touch " + " ".join(str(d) for d in done_files))

# Shared body for the Augustus GTF->GenePred conversion rules. An empty GTF
# (a genome with no Augustus predictions for that mode) yields an empty GenePred.
AUGUSTUS_GTF_TO_GP_SHELL = r"""
if [ -s {input.gtf} ]; then
    gtfToGenePred -genePredExt {input.gtf} {output.gp} &> {log}
else
    echo "Empty Augustus GTF - creating empty GenePred" > {log}
    touch {output.gp}
fi
"""

def _resolve_conda_env():
    """Env name for cluster job activation: active session, else config.

    No baked-in default (e.g. ``cat2``). The install name lives in
    ``environment.yaml``; runtime must activate that env or set ``conda_env``.
    """
    env = (os.environ.get("CONDA_DEFAULT_ENV") or config.get("conda_env") or "").strip()
    if not env:
        raise ValueError(
            "Cannot determine conda env for cluster job scripts. "
            "Activate your environment before running snakemake "
            "(so CONDA_DEFAULT_ENV is set), or set conda_env in your config."
        )
    return env


def _conda_activate_bash():
    """Bash snippet that activates the controller's conda env inside a cluster job.

    SGE/SLURM ``-V`` / env propagation alone is unreliable: compute nodes often
    end up with system ``python3`` on PATH, which then fails on conda-only
    imports (e.g. ``bx``). Explicitly re-activate here. Runs *before*
    ``set -u`` so conda's init scripts are safe.
    """
    env = _resolve_conda_env()
    return f"""
# Re-activate conda (do not rely on #$ -V / --export alone for PATH).
if [ -n "${{CONDA_EXE:-}}" ] && [ -f "$(dirname "$(dirname "$CONDA_EXE")")/etc/profile.d/conda.sh" ]; then
  # shellcheck source=/dev/null
  source "$(dirname "$(dirname "$CONDA_EXE")")/etc/profile.d/conda.sh"
elif [ -f "${{HOME}}/miniconda3/etc/profile.d/conda.sh" ]; then
  # shellcheck source=/dev/null
  source "${{HOME}}/miniconda3/etc/profile.d/conda.sh"
elif [ -f "${{HOME}}/mambaforge/etc/profile.d/conda.sh" ]; then
  # shellcheck source=/dev/null
  source "${{HOME}}/mambaforge/etc/profile.d/conda.sh"
fi
conda activate {shlex.quote(env)}
export PATH="${{CONDA_PREFIX}}/bin:$PATH:{CAT2_STANDALONES}"
"""

def build_sbatch_header(rule_name, job_name, log_out, log_err):
    """Backend-agnostic scheduler header for a job script.
    """
    return SCHEDULER.header(
        job_name=job_name,
        cpus=get_res(rule_name, 'cpus'),
        mem=get_res(rule_name, 'mem'),
        walltime=get_res(rule_name, 'time'),
        log_out=log_out,
        log_err=log_err,
        partition=_slurm_partition(rule_name),
        queue=_slurm_partition(rule_name),
    ) + _conda_activate_bash() + f"cd {CAT2_ROOT}\n" + "set -euo pipefail\n"

def build_minisplice_step(
    *,
    work_dir,
    genome,
    genome_fasta,
    chrom_sizes,
    minisplice_model,
    minisplice_calibration,
    splice_scores_out,
    log_path,
    use_slurm_array,
    cpus,
):
    """Return bash for minisplice predict.

    minisplice aborts on multi-FASTA input, so predict is always per contig.
    Compact assemblies may use a nested cluster array; fragmented genomes run
    those contig jobs inside the parent process with GNU parallel / xargs.

    ``cpus`` is the parent rule's allocated cores (cluster request or local
    Snakemake threads).
    """
    parallel = get_res("run_miniprot", "minisplice_parallel")
    chrom_list = f"{work_dir}/miniprot/{genome}_minisplice_chroms.txt"
    chrom_fa_dir = f"{work_dir}/miniprot/{genome}_minisplice_chrom_fasta"
    chrom_scores_dir = f"{work_dir}/miniprot/{genome}_minisplice_by_chrom"
    array_script = f"{work_dir}/miniprot/{genome}_minisplice_array.sh"
    cpus = max(1, int(cpus))
    task_id_env = SCHEDULER.task_id_env()  # SLURM_ARRAY_TASK_ID or SGE_TASK_ID

    with open(chrom_sizes) as chrom_sizes_f:
        chroms = [line.split()[0] for line in chrom_sizes_f if line.strip()]
    if not chroms:
        raise ValueError(f"No chromosomes found in {chrom_sizes}")

    with open(chrom_list, "w") as chrom_list_f:
        chrom_list_f.write("\n".join(chroms) + "\n")

    num_chroms = len(chroms)
    merge_scores = f"""
# Merge per-chromosome splice scores (order matches chrom.sizes).
# Empty .tsv is OK: minisplice can exit 0 with no sites on short/simple contigs.
: > {splice_scores_out}
while read -r chrom _rest; do
    [[ -z "$chrom" ]] && continue
    chrom_tsv="{chrom_scores_dir}/${{chrom}}.tsv"
    if [[ ! -f "$chrom_tsv" ]]; then
        echo "ERROR: missing minisplice scores for $chrom" >> {log_path}
        exit 1
    fi
    cat "$chrom_tsv" >> {splice_scores_out}
done < {chrom_sizes}
echo "minisplice predict completed ({num_chroms} chromosomes merged)" >> {log_path}
"""

    minisplice_cpus = int(get_res("run_miniprot", "minisplice_cpus"))
    minisplice_cpus = max(1, min(minisplice_cpus, cpus))
    # GNU parallel / xargs workers inside the parent job. Nested SLURM arrays
    # are only used below when the chrom count is small.
    in_parent_jobs = max(1, cpus // minisplice_cpus)
    if use_slurm_array:
        in_parent_jobs = min(in_parent_jobs, int(get_res("run_miniprot", "minisplice_max_concurrent")))
    else:
        in_parent_jobs = min(in_parent_jobs, int(get_local_res("run_miniprot", "minisplice_max_jobs")))
    if not parallel:
        in_parent_jobs = 1

    in_parent_step = f"""
# Step 0: Run minisplice predict per sequence inside this job.
# minisplice segfaults / aborts on multi-FASTA input, so each contig is a
# separate predict. No nested cluster array.
echo "Running minisplice predict on {num_chroms} sequences ({in_parent_jobs} jobs x {minisplice_cpus} threads)..." >> {log_path}
mkdir -p {chrom_fa_dir} {chrom_scores_dir}
run_minisplice_chrom() {{
    local chrom="$1"
    local chrom_fa="{chrom_fa_dir}/${{chrom}}.fa"
    local chrom_tsv="{chrom_scores_dir}/${{chrom}}.tsv"
    samtools faidx {genome_fasta} "$chrom" > "$chrom_fa"
    minisplice predict -t {minisplice_cpus} -c {minisplice_calibration} {minisplice_model} "$chrom_fa" > "$chrom_tsv"
    rm -f "$chrom_fa"
}}
export -f run_minisplice_chrom
if command -v parallel >/dev/null 2>&1; then
    parallel --will-cite -j {in_parent_jobs} run_minisplice_chrom :::: {chrom_list} >> {log_path} 2>&1
elif command -v xargs >/dev/null 2>&1; then
    xargs -a {chrom_list} -P {in_parent_jobs} -I{{}} bash -c 'run_minisplice_chrom "$1"' _ {{}} >> {log_path} 2>&1
else
    while read -r chrom; do
        [[ -z "$chrom" ]] && continue
        run_minisplice_chrom "$chrom"
    done < {chrom_list}
fi
{merge_scores}
"""

    max_array_tasks = int(get_res("run_miniprot", "minisplice_max_array_tasks"))
    # Nested per-chrom arrays are for compact assemblies only. Cactus ancestors
    # have hundreds/thousands of scaffolds; those stay in-process (above).
    use_nested_array = (
        bool(parallel)
        and use_slurm_array
        and max_array_tasks > 0
        and num_chroms <= max_array_tasks
    )
    if not use_nested_array:
        return in_parent_step

    per_chrom_body = f"""
set -euo pipefail
TASK_ID="${{{task_id_env}:-${{SLURM_ARRAY_TASK_ID:-${{SGE_TASK_ID:-$1}}}}}}"
CHROM=$(sed -n "${{TASK_ID}}p" {chrom_list})
if [[ -z "$CHROM" ]]; then
    echo "ERROR: no chromosome for task id ${{TASK_ID}}" >&2
    exit 1
fi
mkdir -p {chrom_fa_dir} {chrom_scores_dir}
CHROM_FA="{chrom_fa_dir}/${{CHROM}}.fa"
CHROM_TSV="{chrom_scores_dir}/${{CHROM}}.tsv"
samtools faidx {genome_fasta} "$CHROM" > "$CHROM_FA"
minisplice predict -t {minisplice_cpus} -c {minisplice_calibration} {minisplice_model} "$CHROM_FA" > "$CHROM_TSV"
"""

    if SCHEDULER.name == "sge":
        array_out = f"{work_dir}/logs/miniprot/{genome}_minisplice_$TASK_ID.out"
        array_err = f"{work_dir}/logs/miniprot/{genome}_minisplice_$TASK_ID.err"
    else:
        array_out = f"{work_dir}/logs/miniprot/{genome}_minisplice_%a_slurm.out"
        array_err = f"{work_dir}/logs/miniprot/{genome}_minisplice_%a_slurm.err"
    array_header = SCHEDULER.header(
        job_name=f"minisplice-{genome}",
        cpus=minisplice_cpus,
        mem=get_res("run_miniprot", "minisplice_mem"),
        walltime=get_res("run_miniprot", "minisplice_time"),
        log_out=array_out,
        log_err=array_err,
        partition=_slurm_partition("run_miniprot"),
        queue=_slurm_partition("run_miniprot"),
        array=(1, num_chroms),
        max_concurrent=get_res("run_miniprot", "minisplice_max_concurrent"),
    )
    with open(array_script, "w") as array_script_f:
        array_script_f.write(array_header + per_chrom_body)

    wait_timeout = int(timeout_s("run_miniprot"))
    if SCHEDULER.name == "sge":
        submit_and_wait = f"""
ARRAY_JOB=$(qsub {array_script} | sed -nE 's/.*Your[[:space:]]+(job|job-array)[[:space:]]+([0-9]+).*/\\2/p')
if [[ -z "$ARRAY_JOB" ]]; then
    echo "ERROR: failed to parse SGE job id from qsub of {array_script}" >> {log_path}
    exit 1
fi
echo "Submitted minisplice array job $ARRAY_JOB ({num_chroms} tasks)" >> {log_path}
while qstat -j "$ARRAY_JOB" &>/dev/null; do
    sleep 30
done
"""
    else:
        submit_and_wait = f"""
ARRAY_JOB=$(sbatch --parsable {array_script})
ARRAY_JOB="${{ARRAY_JOB%%;*}}"
if [[ -z "$ARRAY_JOB" ]]; then
    echo "ERROR: failed to parse SLURM job id from sbatch of {array_script}" >> {log_path}
    exit 1
fi
echo "Submitted minisplice array job $ARRAY_JOB ({num_chroms} tasks)" >> {log_path}
python3 - "$ARRAY_JOB" {num_chroms} {wait_timeout} <<'PY'
import sys
from cat.scheduler import get_scheduler
job_id, n, timeout = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
res = get_scheduler("slurm").wait(job_id, num_tasks=n, timeout_s=timeout)
if not res.ok:
    sys.stderr.write(f"minisplice array {{job_id}} failed: {{res.detail}}\\n")
    sys.exit(1)
PY
"""

    return f"""
# Step 0: Run minisplice predict per chromosome ({SCHEDULER.name} array)
echo "Running minisplice predict on {num_chroms} chromosomes..." >> {log_path}
mkdir -p {chrom_fa_dir} {chrom_scores_dir}
{submit_and_wait}
{merge_scores}
"""

_TRANSIENT_JOB_STATES = (
    "RUNNING", "PENDING", "COMPLETING", "CONFIGURING", "REQUEUED", "RESIZING",
)


def _log_write(log_handle, msg):
    log_handle.write(msg if msg.endswith("\n") else msg + "\n")
    flush = getattr(log_handle, "flush", None)
    if callable(flush):
        flush()


def wait_for_outputs(paths, log_handle=None, timeout_s=300, interval_s=10, min_bytes=0):
    """Retry until every path exists and has a stable size.

    Cluster NFS often lags close-to-open visibility by tens of seconds after
    the producer exits. A single exists() check would mark a successful job
    as failed, and Snakemake would then delete the outputs that *are* visible.

    Empty files are valid (``touch`` sentinels, ``duplicates.txt`` with no
    duplicates). Require a non-empty file only by passing ``min_bytes>0``;
    expensive tools should still ``test -s`` in the job script themselves.
    """
    import os as _os
    import time as _t

    paths = [str(p) for p in paths]
    if not paths:
        return []
    deadline = _t.time() + timeout_s
    last_sizes = {p: -1 for p in paths}
    while _t.time() < deadline:
        missing = []
        sizes = {}
        for p in paths:
            if not _os.path.exists(p):
                missing.append(p)
                continue
            sz = _os.path.getsize(p)
            sizes[p] = sz
            if sz < min_bytes:
                missing.append(f"{p} (empty)")
        if missing:
            last_sizes = {p: sizes.get(p, -1) for p in paths}
            left = max(0, int(deadline - _t.time()))
            if log_handle is not None:
                _log_write(
                    log_handle,
                    f"waiting for outputs ({left}s left): {', '.join(missing)}",
                )
            _t.sleep(interval_s)
            continue
        if all(sizes[p] == last_sizes.get(p) for p in paths):
            return []
        last_sizes = sizes
        _t.sleep(interval_s)
    return [
        p for p in paths
        if not _os.path.exists(p) or _os.path.getsize(p) < min_bytes
    ]


# Longest a submitted job may sit in the queue before the controller gives up.
MAX_QUEUE_WAIT_S = 72 * 3600


def run_or_submit(script_body, job_script_path, outputs_to_check,
                  log_handle, rule_name, max_wait_s=14400, check_interval_s=30):
    """Write a job script and run it via the active backend.
    """
    import subprocess as _sp
    import time as _t

    if IS_CLUSTER:
        SCHEDULER.write_script(script_body, job_script_path)
        try:
            job_id = SCHEDULER.submit(job_script_path)
        except Exception as exc:
            msg = f"[{rule_name}] submit failed: {exc}"
            _log_write(log_handle, msg)
            raise RuntimeError(msg) from exc
        _log_write(log_handle, f"Submitted: {SCHEDULER.name} job {job_id}")
        # elapsed counts only time the job is running (or of unknown state):
        # on a busy cluster a job can queue longer than max_wait_s, and the
        # controller must not give up on a job that has not started.
        elapsed = 0
        queued_s = 0
        while elapsed < max_wait_s:
            if SCHEDULER.job_running(job_id) is False:
                if queued_s >= MAX_QUEUE_WAIT_S:
                    SCHEDULER.cancel(job_id)
                    msg = (f"[{rule_name}] job {job_id} still queued after "
                           f"{queued_s // 3600}h; cancelled")
                    _log_write(log_handle, msg)
                    raise RuntimeError(msg)
                _t.sleep(check_interval_s)
                queued_s += check_interval_s
                continue
            if not SCHEDULER.job_present(job_id):
                # squeue can drop a job a few seconds before sacct is final.
                _t.sleep(5)
                elapsed += 5
                result = SCHEDULER.verify_completed(job_id)
                if not result.ok:
                    detail = result.detail or ""
                    if any(tok in detail for tok in _TRANSIENT_JOB_STATES):
                        _log_write(
                            log_handle,
                            f"[{rule_name}] job {job_id} not in squeue yet "
                            f"sacct={detail}; keep waiting",
                        )
                    else:
                        msg = (
                            f"[{rule_name}] cluster job {job_id} failed: "
                            f"{result.detail}"
                        )
                        _log_write(log_handle, msg)
                        raise RuntimeError(msg)
                else:
                    missing = wait_for_outputs(outputs_to_check, log_handle)
                    if missing:
                        msg = (
                            f"[{rule_name}] cluster job {job_id} finished but "
                            f"outputs missing: {', '.join(str(p) for p in missing)}"
                        )
                        _log_write(log_handle, msg)
                        raise RuntimeError(msg)
                    _log_write(
                        log_handle,
                        f"[{rule_name}] completed after {elapsed}s",
                    )
                    return
            _t.sleep(check_interval_s)
            elapsed += check_interval_s
        msg = f"[{rule_name}] timed out after {max_wait_s}s"
        _log_write(log_handle, msg)
        raise RuntimeError(msg)
    else:
        clean = "\n".join(
            line for line in script_body.splitlines()
            if not line.startswith("#SBATCH") and not line.startswith("#$") and line != "#!/bin/bash"
        )
        _log_write(log_handle, f"[{rule_name}] running locally")
        result = _sp.run(['bash', '-euo', 'pipefail', '-c', clean])
        if result.returncode != 0:
            msg = f"[{rule_name}] local run failed (rc={result.returncode})"
            _log_write(log_handle, msg)
            raise RuntimeError(msg)
        missing = wait_for_outputs(outputs_to_check, log_handle, timeout_s=60, interval_s=5)
        if missing:
            msg = (
                f"[{rule_name}] local run finished but outputs missing: "
                f"{', '.join(str(p) for p in missing)}"
            )
            _log_write(log_handle, msg)
            raise RuntimeError(msg)

# ─── localrules ───────────────────────────────────────────────────────────────
# In SLURM mode, the sbatch-submitting rules are lightweight wrappers (use
# minimal controller resources). In local mode they do real work but are still
# declared local so Snakemake doesn't double-count their threads — actual
# concurrency is gated by threads: / mem_gb: in each rule's resources block.
localrules: setup_pipeline_directories, build_db, prepare_genome_files, \
    build_miniprot_index, normalize_reference_gff3, prepare_reference_files, transmap_map_psl, run_miniprot, run_transcript_map, \
    run_liftoff, run_chaining_per_genome, transmap_unfiltered_gtf, minimap2_bam, \
    bam_to_chain, transmap_pairwise_map_psl, augustus_run_tm_and_tmr, \
    augustus_run_tm_only, augustus_run_tm_pairwise_and_tmr_pairwise, \
    augustus_run_tm_pairwise_only, run_augustus_pb, \
    stringtie_merge_bams, stringtie_sort_bams, stringtie_run, \
    convert_stringtie_to_strg, convert_strg_gtf_to_gp

rule setup_pipeline_directories:
    """Create all necessary directories for the pipeline."""
    output:
        setup_done = str(WORK_DIR / ".setup_done")
    params:
        work_dir = WORK_DIR,
        toil_dir = TOIL_BASE_JOB_STORE_DIR
    resources:
        mem_gb=snk_mem_gb("setup_pipeline_directories"),

        time_h=1,
        job_id=lambda wildcards, attempt: f"setup-{attempt}"
    run:
        # Define directory structure
        directories = [
            "genome_files", "reference", "hints_database", "chaining",
            "miniprot", "stringtie", "txTM", "liftoff", "transMap", "augustus",
            "augustus_pb", "databases", "transcript_alignment", 
            "consensus_gene_set", "chaining_bam", "transMap_pairwise",
            "plots"
        ]
        
        log_directories = [
            "prepare_genome_files", "prepare_reference_files", "generate_hints",
            "build_db", "chaining", "stringtie_merge", "stringtie_sort", 
            "stringtie_run",
            "miniprot", "txTM", "liftoff", "liftoff_process", "transcript_map",
            "transmap_map",
            "transmap_filter", "transmap_evaluate", "transmap_gtf",
            "augustus_extract_coding_gp", "augustus_run", "augustus_convert",
            "augustus_pb", "find_denovo_parents", "fix_augmp_gene_names",
            "isoseq_structures", "align_transcripts", "evaluate_transcripts",
            "consensus", "minimap2_bam", "bam_to_chain", "transmap_pairwise_map",
            "transmap_pairwise_filter"
        ]
        
        # Create main directories
        for directory in directories:
            Path(params.work_dir, directory).mkdir(parents=True, exist_ok=True)
            
        # Create log directories  
        for log_dir in log_directories:
            Path(params.work_dir, "logs", log_dir).mkdir(parents=True, exist_ok=True)
            
        # Create toil job store directory
        Path(params.toil_dir).mkdir(parents=True, exist_ok=True)
        
        # Touch completion marker
        Path(output.setup_done).touch()

rule all:
    """Main target rule that triggers the complete pipeline.

    Marked default_target so a bare `snakemake` invocation runs the whole pipeline
    even though `setup_pipeline_directories` is defined earlier in the file (in
    Snakemake the first-defined rule is otherwise the default target).
    """
    default_target: True
    input:
        pipeline_complete = str(WORK_DIR / "pipeline.complete.done"),
        setup_done = rules.setup_pipeline_directories.output.setup_done,
        consensus_files = consensus_files

rule all_novel_annotated:
    """Span-cap → consensus → refine → novel for every annotated genome.

    Use this instead of ``all`` when remaking the gene set without plots or
    Augustus. ``all`` stops at ``{genome}_consensus.gp`` and does not pull
    protein refine or novel annotation.
    """
    input:
        expand(
            str(WORK_DIR / "consensus_gene_set/{genome}_consensus_novel_annotated.gp"),
            genome=ANNOTATION_GENOMES,
        )

rule all_with_cleanup:
    """Complete pipeline with cleanup of log files and done markers."""
    input:
        cleanup_done = str(WORK_DIR / "cleanup.complete")

rule prepare_genome_files:
    """
    Submits genome file preparation as a SLURM job to extract genome sequences 
    from HAL and create required indices.
    """
    input:
        hal = config['hal']
    output:
        fasta = WORK_DIR / "genome_files/{genome}.fa",
        two_bit = WORK_DIR / "genome_files/{genome}.2bit", 
        sizes = WORK_DIR / "genome_files/{genome}.chrom.sizes",
        fasta_index = WORK_DIR / "genome_files/{genome}.fa.fai",
    wildcard_constraints:
        genome = f"({'|'.join(ALL_GENOMES)})"
    threads: 1 if IS_CLUSTER else get_local_res("prepare_genome_files", "threads")
    resources:
        mem_gb=snk_mem_gb("prepare_genome_files"),
        time_h=snk_time_h("prepare_genome_files"),
        job_id=lambda wildcards, attempt: f"prep-genome-submit-{wildcards.genome}-{attempt}"
    log:
        WORK_DIR / "logs/prepare_genome_files/{genome}.log"
    run:
        import os
        import subprocess
        import time

        # Get paths and variables
        work_dir = config['work_dir']
        genome = wildcards.genome
        job_script = f"{work_dir}/genome_files/{genome}_prepare_job.sh"

        script_content = build_sbatch_header(
            "prepare_genome_files",
            f"prep-genome-{genome}",
            f"{work_dir}/logs/prepare_genome_files/{genome}_slurm.out",
            f"{work_dir}/logs/prepare_genome_files/{genome}_slurm.err"
        ) + f"""
# Log start time
echo "Starting genome preparation for: {genome}"
echo "Job ID: ${{SLURM_JOB_ID:-${{JOB_ID:-$$}}}}"
echo "Node: $(hostname)"
echo "Start time: $(date)"

# Extract FASTA from HAL
hal2fasta {input.hal} {genome} > {output.fasta} 2>> {log[0]}

# Create 2bit file
faToTwoBit {output.fasta} {output.two_bit} 2>> {log[0]}

# Generate chromosome sizes
faSize -detailed {output.fasta} > {output.sizes} 2>> {log[0]}

# Index FASTA for pysam
samtools faidx {output.fasta} 2>> {log[0]}

# Log completion
echo "Completed genome preparation for: {genome}"
echo "End time: $(date)"
"""

        with open(log[0], 'a') as log_file:
            log_file.write(f"Submitting genome preparation job for {genome}...\n")
            run_or_submit(
                script_content,
                job_script,
                [output.fasta, output.two_bit, output.sizes, output.fasta_index],
                log_file,
                "prepare_genome_files",
                max_wait_s=timeout_s("prepare_genome_files")
            )

rule build_miniprot_index:
    """Build the miniprot .mpi index from the genome FASTA.

    Split out of prepare_genome_files so the index can be dropped after
    run_miniprot without forcing a HAL extract / 2bit rebuild.
    """
    input:
        fasta=WORK_DIR / "genome_files/{genome}.fa",
    output:
        protein_index=maybe_temp(WORK_DIR / "genome_files/{genome}.mpi"),
    wildcard_constraints:
        genome=AUGMP_GENOME_WC,
    threads: 1 if IS_CLUSTER else get_local_res("build_miniprot_index", "threads")
    resources:
        mem_gb=snk_mem_gb("build_miniprot_index"),
        time_h=snk_time_h("build_miniprot_index"),
        job_id=lambda wildcards, attempt: f"miniprot-index-{wildcards.genome}-{attempt}",
    log:
        WORK_DIR / "logs/prepare_genome_files/{genome}_mpi.log"
    run:
        work_dir = config["work_dir"]
        genome = wildcards.genome
        job_script = f"{work_dir}/genome_files/{genome}_mpi_job.sh"
        cpus = job_cpus("build_miniprot_index", threads)
        script_content = build_sbatch_header(
            "build_miniprot_index",
            f"mpi-{genome}",
            f"{work_dir}/logs/prepare_genome_files/{genome}_mpi_slurm.out",
            f"{work_dir}/logs/prepare_genome_files/{genome}_mpi_slurm.err",
        ) + f"""
echo "Building miniprot index for: {genome}"
echo "Start time: $(date)"
miniprot -t{cpus} -d {output.protein_index} {input.fasta} 2>> {log[0]}
echo "Completed miniprot index for: {genome}"
echo "End time: $(date)"
"""
        with open(log[0], "a") as log_file:
            log_file.write(f"Submitting miniprot index job for {genome}...\n")
            run_or_submit(
                script_content,
                job_script,
                [output.protein_index],
                log_file,
                "build_miniprot_index",
                max_wait_s=timeout_s("build_miniprot_index"),
            )

rule init_target_genome_database:
    """Create empty SQLite placeholder for target genomes (ref DB comes from prepare_reference_files)."""
    input:
        fasta=WORK_DIR / "genome_files/{genome}.fa",
    output:
        genome_db=WORK_DIR / "databases/{genome}.db",
    wildcard_constraints:
        genome=f"({ANNOTATION_GENOME_WC})",
    resources:
        mem_gb=snk_mem_gb("init_target_genome_database"),

        time_h=1,
        job_id=lambda wildcards, attempt: f"init-db-{wildcards.genome}-{attempt}",
    shell:
        "touch {output.genome_db}"

rule normalize_reference_gff3:
    """Native Ensembl GFF3 -> GENCODE-style GFF3 (only used when the reference is not GENCODE-style)."""
    input:
        gff3 = config["annotation"]
    output:
        gff3 = WORK_DIR / f"reference/{REF_GENOME}.normalized.gff3"
    log:
        WORK_DIR / f"logs/prepare_reference_files/{REF_GENOME}.normalize.log"
    run:
        with open(log[0], "a") as log_file:
            run_or_submit(
                build_sbatch_header(
                    "prepare_reference_files", f"norm-ref-{REF_GENOME}",
                    f"{config['work_dir']}/logs/prepare_reference_files/{REF_GENOME}_normalize_slurm.out",
                    f"{config['work_dir']}/logs/prepare_reference_files/{REF_GENOME}_normalize_slurm.err",
                ) + f"""
python -m cat.reference_gff3 ensembl {input.gff3} {output.gff3} 2>> {log[0]}
""",
                f"{config['work_dir']}/reference/{REF_GENOME}_normalize_job.sh",
                [output.gff3], log_file, "prepare_reference_files",
                max_wait_s=timeout_s("prepare_reference_files"))


rule prepare_reference_files:
    """
    Submits reference file preparation as a SLURM job to process reference 
    annotation into various formats and create databases.
    """
    input:
        gff3 = REF_ANNOTATION,
        ref_fasta = WORK_DIR / f"genome_files/{REF_GENOME}.fa",
        ref_sizes = WORK_DIR / f"genome_files/{REF_GENOME}.chrom.sizes"
    output:
        gp = WORK_DIR / f"reference/{REF_GENOME}.gp",
        attrs = WORK_DIR / f"reference/{REF_GENOME}.gp_attrs", 
        gtf = WORK_DIR / f"reference/{REF_GENOME}.gtf",
        bed = WORK_DIR / f"reference/{REF_GENOME}.bed",
        transcript_fasta = WORK_DIR / f"reference/{REF_GENOME}.fa",
        transcript_fasta_index = WORK_DIR / f"reference/{REF_GENOME}.fa.fai",
        psl = WORK_DIR / f"reference/{REF_GENOME}.psl",
        duplicates = WORK_DIR / f"reference/{REF_GENOME}.duplicates.txt",
        db = WORK_DIR / f"databases/{REF_GENOME}.db",
        db_ready = WORK_DIR / f"databases/{REF_GENOME}.db.ready"
    threads: 1 if IS_CLUSTER else get_local_res("prepare_reference_files", "threads")
    resources:
        mem_gb=snk_mem_gb("prepare_reference_files"),
        time_h=snk_time_h("prepare_reference_files"),
        job_id=lambda wildcards, attempt: f"prep-ref-submit-{attempt}"
    log:
        WORK_DIR / f"logs/prepare_reference_files/{REF_GENOME}.log"
    run:
        import os
        import subprocess
        import time

        # Get paths and variables
        work_dir = config['work_dir']
        job_script = f"{work_dir}/reference/{REF_GENOME}_prepare_job.sh"

        script_content = build_sbatch_header(
            "prepare_reference_files",
            f"prep-ref-{REF_GENOME}",
            f"{work_dir}/logs/prepare_reference_files/{REF_GENOME}_slurm.out",
            f"{work_dir}/logs/prepare_reference_files/{REF_GENOME}_slurm.err"
        ) + f"""
# Log start time
echo "Starting reference preparation for: {REF_GENOME}"
echo "Job ID: ${{SLURM_JOB_ID:-${{JOB_ID:-$$}}}}"
echo "Node: $(hostname)"
echo "Start time: $(date)"

# Convert GFF3 to GenePred with attributes.
# -refseqHacks / -honorStartStopCodons required for NCBI-style cleaned GFF3
# (keeps lncRNA / pseudogene / guide_RNA models that plain gff3ToGenePred drops).
gff3ToGenePred -rnaNameAttr=transcript_id -geneNameAttr=gene_id \\
    -honorStartStopCodons -refseqHacks \\
    -attrsOut={output.attrs} {input.gff3} {output.gp} 2>> {log[0]}

# Generate GTF from GenePred
genePredToGtf file {output.gp} -utr -honorCdsStat -source=CAT {output.gtf} 2>> {log[0]}

# Generate BED from GenePred
genePredToBed {output.gp} {output.bed} 2>> {log[0]}

# Extract transcript sequences
gffread {output.gtf} -g {input.ref_fasta} -w {output.transcript_fasta} 2>> {log[0]}

# Index transcript FASTA
samtools faidx {output.transcript_fasta} 2>> {log[0]}

# Generate PSL alignment
genePredToFakePsl -chromSize={input.ref_sizes} noDB {output.gp} {output.psl} /dev/null 2>> {log[0]}

# Find duplicate transcript IDs
( gff3ToGenePred -rnaNameAttr=transcript_id -geneNameAttr=gene_id \\
    -honorStartStopCodons -refseqHacks \\
    -attrsOut=/dev/null {input.gff3} /dev/stdout 2>/dev/null || true ) \\
| awk '{{print $1}}' | sort | uniq -d > {output.duplicates} 2>> {log[0]}

# Recover gene-only GFF3 features (pseudogenes / ncRNA genes without transcript
# children) as synthetic single-exon transcripts. Streams the GFF3 — no gffutils DB.
python -m cat.augment_reference_for_lifting \\
    --gff3      {input.gff3} \\
    --ref-gp    {output.gp} \\
    --ref-fa    {output.transcript_fasta} \\
    --genome-fa {input.ref_fasta} \\
    --gp-attrs  {output.attrs} 2>> {log[0]}

# Regenerate GTF / BED / PSL so they include the synthetic entries
genePredToGtf file {output.gp} -utr -honorCdsStat -source=CAT {output.gtf} 2>> {log[0]}
genePredToBed {output.gp} {output.bed} 2>> {log[0]}
genePredToFakePsl -chromSize={input.ref_sizes} noDB {output.gp} {output.psl} /dev/null 2>> {log[0]}

# Create annotation database from (possibly augmented) GP + gp_attrs
python3 - <<EOF 2>> {log[0]}
from tools.sqlInterface import Annotation
from tools.sqlite import write_dataframes
from tools.gff3 import parse_gff3

df = parse_gff3("{output.attrs}", "{output.gp}")
table = Annotation.__tablename__
write_dataframes("{output.db}", [(table, df)])
EOF

# Create completion marker to signal database is ready
touch {output.db_ready}

# Log completion
echo "Completed reference preparation for: {REF_GENOME}"
echo "End time: $(date)"
"""

        with open(log[0], 'a') as log_file:
            log_file.write(f"Submitting reference preparation job for {REF_GENOME}...\n")
            run_or_submit(
                script_content,
                job_script,
                [output.gp, output.attrs, output.gtf, output.bed, output.transcript_fasta,
                 output.transcript_fasta_index, output.psl, output.duplicates, output.db,
                 output.db_ready],
                log_file,
                "prepare_reference_files",
                max_wait_s=timeout_s("prepare_reference_files")
            )

rule transmap_map_psl:
    """
    Submits transMap PSL mapping as a SLURM job to map reference PSL alignments 
    to target genome using chain files.
    """
    input:
        target_2bit=f"{config['work_dir']}/genome_files/{{genome}}.2bit",
        chain_file=f"{config['work_dir']}/chaining/{{genome}}/{config['ref_genome']}-{{genome}}.chain",
        ref_psl=f"{config['work_dir']}/reference/{config['ref_genome']}.psl",
        ref_fa=f"{config['work_dir']}/reference/{config['ref_genome']}.fa",
        ref_gp=f"{config['work_dir']}/reference/{config['ref_genome']}.gp"
    wildcard_constraints:
        genome = ANNOTATION_GENOME_WC
    output:
        # Keep the raw PSL. Marking it temp() deletes it after filter and then
        # -R transmap_filter remakes mapping plus every Augustus/align consumer
        # of filtered.gp.
        tm_psl=f"{config['work_dir']}/transMap/{{genome}}.psl",
        tm_gp=f"{config['work_dir']}/transMap/{{genome}}.gp"
    threads: 1 if IS_CLUSTER else get_local_res("transmap_map_psl", "threads")
    resources:
        mem_gb=snk_mem_gb("transmap_map_psl"),
        time_h=snk_time_h("transmap_map_psl"),
        job_id=lambda wildcards, attempt: f"transmap-map-submit-{wildcards.genome}-{attempt}"
    log:
        f"{config['work_dir']}/logs/transmap_map/{{genome}}.log"
    run:
        import os
        import subprocess
        import time

        # Get paths and variables
        work_dir = config['work_dir']
        genome = wildcards.genome
        job_script = f"{work_dir}/transMap/{genome}_map_job.sh"

        script_content = build_sbatch_header(
            "transmap_map_psl",
            f"transmap-{genome}",
            f"{work_dir}/logs/transmap_map/{genome}_slurm.out",
            f"{work_dir}/logs/transmap_map/{genome}_slurm.err"
        ) + f"""
# Log start time
echo "Starting transMap PSL mapping for: {genome}"
echo "Job ID: ${{SLURM_JOB_ID:-${{JOB_ID:-$$}}}}"
echo "Node: $(hostname)"
echo "Start time: $(date)"

# Run pslMap, trying both normal and -swapMap in case chain is reversed
(pslMap -chainMapFile {input.ref_psl} {input.chain_file} stdout || \\
 pslMap -swapMap -chainMapFile {input.ref_psl} {input.chain_file} stdout) | \\
pslMapPostChain stdin stdout | \\
sort --parallel={job_cpus('transmap_map_psl', threads)} -k14,14 -k16,16n | \\
pslRecalcMatch stdin {input.target_2bit} {input.ref_fa} stdout | \\
sort --parallel={job_cpus('transmap_map_psl', threads)} -k10,10 > {output.tm_psl} 2> {log[0]}

# Convert the raw PSL to GenePred
transMapPslToGenePred -nonCodingGapFillMax=80 -codingGapFillMax=50 \\
    {input.ref_gp} {output.tm_psl} {output.tm_gp} 2>> {log[0]}
{restore_introns_cmd(input.ref_psl, output.tm_psl, output.tm_gp)} 2>> {log[0]}

# Log completion
echo "Completed transMap PSL mapping for: {genome}"
echo "End time: $(date)"
"""

        with open(log[0], 'a') as log_file:
            log_file.write(f"Submitting transMap PSL mapping job for {genome}...\n")
            run_or_submit(
                script_content,
                job_script,
                [output.tm_psl, output.tm_gp],
                log_file,
                "transmap_map_psl",
                max_wait_s=timeout_s("transmap_map_psl")
            )

rule transmap_filter:
    input:
        # Wait for init_target_genome_database: it (re)creates this DB file, and Snakemake
        # deletes a job's output before running it, so a write made earlier is lost.
        # ancient(): the DB is a shared mutable container; its mtime is not a rerun trigger.
        genome_db=ancient(f"{config['work_dir']}/databases/{{genome}}.db"),
        tm_psl=f"{config['work_dir']}/transMap/{{genome}}.psl",
        tm_gp=f"{config['work_dir']}/transMap/{{genome}}.gp",
        ref_psl=f"{config['work_dir']}/reference/{config['ref_genome']}.psl",
        ref_db=f"{config['work_dir']}/databases/{config['ref_genome']}.db",
        annotation_gp=f"{config['work_dir']}/reference/{config['ref_genome']}.gp"
    output:
        filtered_psl=f"{config['work_dir']}/transMap/{{genome}}_filtered.psl",
        filtered_gp=f"{config['work_dir']}/transMap/{{genome}}_filtered.gp",
        metrics_json=f"{config['work_dir']}/transMap/{{genome}}_filter_tm_metrics.json",
        resolved_df=temp(f"{config['work_dir']}/transMap/{{genome}}_resolved_df.pkl")
    wildcard_constraints:
        genome = ANNOTATION_GENOME_WC
    params:
        db_path=f"{config['work_dir']}/databases/{{genome}}.db",
        restore_introns=lambda wc, input, output: restore_introns_cmd(input.ref_psl, output.filtered_psl, output.filtered_gp),
        # Honour input.yaml's `global_near_best` as a fallback (historical key name).
        global_near_best=rcfg("tm_global_near_best", config.get("global_near_best", 0.1)),
        filter_overlapping_genes="--filter-overlapping-genes" if cfg_bool(rcfg("tm_filter_overlapping", True)) else "",
        overlapping_ignore_bases=config.get("tm_overlapping_ignore_bases", 0),
        min_cover=rcfg("tm_min_cover", 0.1),
        min_span=rcfg("tm_min_span", 0.2),
        max_ref_span=rcfg("tm_max_ref_span", 5),
        paralog_rescue_min_coverage=rcfg("tm_paralog_rescue_min_coverage", 0.5),
        script="cat.filter_transmap"
    log:
        f"{config['work_dir']}/logs/transmap_filter/{{genome}}.log"
    resources:
        mem_gb=snk_mem_gb("transmap_filter"),

        time_h=4,
        job_id=lambda wildcards, attempt: f"tm-filter-{wildcards.genome}-{attempt}"
    shell:
        """
        set -euo pipefail
        python -m {params.script} \
            --tm-psl {input.tm_psl} \
            --ref-psl {input.ref_psl} \
            --tm-gp {input.tm_gp} \
            --db-path {input.ref_db} \
            --filtered-psl {output.filtered_psl} \
            --filtered-gp {output.filtered_gp} \
            --metrics-json {output.metrics_json} \
            --resolved-df {output.resolved_df} \
            --global-near-best {params.global_near_best} \
            --overlapping-ignore-bases {params.overlapping_ignore_bases} \
            --min-cover {params.min_cover} \
            --min-span {params.min_span} \
            --max-ref-span {params.max_ref_span} \
            --paralog-rescue-min-coverage {params.paralog_rescue_min_coverage} \
            {params.filter_overlapping_genes}

        python3 - <<PY
import pandas as pd
from tools.sqlInterface import TmFilterEval
from tools.sqlite import write_dataframes
table = TmFilterEval.__tablename__
genome_db="{params.db_path}"
res_df = pd.read_pickle("{output.resolved_df}")
write_dataframes(genome_db, [(table, res_df)])
PY

        transMapPslToGenePred -nonCodingGapFillMax=80 -codingGapFillMax=50 {input.annotation_gp} {output.filtered_psl} {output.filtered_gp}
        {params.restore_introns}
        """

rule transmap_evaluate:
    """
    Evaluates filtered transMap alignments on various quality metrics
    and loads the results into the genome database.
    """
    input:
        # Wait for init_target_genome_database: it (re)creates this DB file, and Snakemake
        # deletes a job's output before running it, so a write made earlier is lost.
        # ancient(): the DB is a shared mutable container; its mtime is not a rerun trigger.
        genome_db=ancient(f"{config['work_dir']}/databases/{{genome}}.db"),
        filtered_psl=f"{config['work_dir']}/transMap/{{genome}}_filtered.psl",
        filtered_gp=f"{config['work_dir']}/transMap/{{genome}}_filtered.gp",
        ref_psl=f"{config['work_dir']}/reference/{config['ref_genome']}.psl",
        ref_gp=f"{config['work_dir']}/reference/{config['ref_genome']}.gp",
        fasta=f"{config['work_dir']}/genome_files/{{genome}}.fa"
    output:
        db_done=f"{config['work_dir']}/databases/{{genome}}.tm_eval.done",
        resolved_df=temp(f"{config['work_dir']}/transMap/{{genome}}_resolved_df_2.pkl")
    wildcard_constraints:
        genome = ANNOTATION_GENOME_WC
    params:
        db_path=f"{config['work_dir']}/databases/{{genome}}.db",
        script="cat.transmap_classify"
    log:
        f"{config['work_dir']}/logs/transmap_evaluate/{{genome}}.log"
    resources:
        mem_gb=snk_mem_gb("transmap_evaluate"),

        time_h=4,
        job_id=lambda wildcards, attempt: f"tm-eval-{wildcards.genome}-{attempt}"
    shell:
        """
        python -m {params.script} \
            --filtered-tm-psl {input.filtered_psl} \
            --filtered-tm-gp {input.filtered_gp} \
            --ref-psl {input.ref_psl} \
            --annotation-gp {input.ref_gp} \
            --fasta {input.fasta} \
            --db-path {params.db_path} \
            --resolved-df {output.resolved_df}
        touch {output.db_done}
        python3 - <<PY
import pandas as pd
from tools.sqlInterface import TmEval
from tools.sqlite import write_dataframes
table = TmEval.__tablename__
genome_db="{params.db_path}"
res_df = pd.read_pickle("{output.resolved_df}")
write_dataframes(genome_db, [(table, res_df)])
PY
        """

rule transmap_unfiltered_gtf:
    """
    Submits transMap unfiltered GTF creation as a SLURM job to create a GTF 
    from the original, unfiltered transmap results for visualization or analysis.
    """
    input:
        tm_psl=f"{config['work_dir']}/transMap/{{genome}}.psl",
        ref_gp=f"{config['work_dir']}/reference/{config['ref_genome']}.gp"
    output:
        gtf=f"{config['work_dir']}/transMap/{{genome}}.gtf"
    wildcard_constraints:
        genome = ANNOTATION_GENOME_WC
    threads: 1 if IS_CLUSTER else get_local_res("transmap_unfiltered_gtf", "threads")
    resources:
        mem_gb=snk_mem_gb("transmap_unfiltered_gtf"),
        time_h=snk_time_h("transmap_unfiltered_gtf"),
        job_id=lambda wildcards, attempt: f"tm-gtf-submit-{wildcards.genome}-{attempt}"
    log:
        f"{config['work_dir']}/logs/transmap_gtf/{{genome}}.log"
    run:
        import os
        import subprocess
        import time

        # Get paths and variables
        work_dir = config['work_dir']
        genome = wildcards.genome
        job_script = f"{work_dir}/transMap/{genome}_unfiltered_gtf_job.sh"

        script_content = build_sbatch_header(
            "transmap_unfiltered_gtf",
            f"transmap-gtf-{genome}",
            f"{work_dir}/logs/transmap_gtf/{genome}_slurm.out",
            f"{work_dir}/logs/transmap_gtf/{genome}_slurm.err"
        ) + f"""
# Log start time
echo "Starting transMap unfiltered GTF creation for: {genome}"
echo "Job ID: ${{SLURM_JOB_ID:-${{JOB_ID:-$$}}}}"
echo "Node: $(hostname)"
echo "Start time: $(date)"

# Convert PSL to GenePred and then to GTF
transMapPslToGenePred -nonCodingGapFillMax=80 -codingGapFillMax=50 \\
    {input.ref_gp} {input.tm_psl} stdout | \\
genePredToGtf file stdin {output.gtf} >> {log[0]}

# Log completion
echo "Completed transMap unfiltered GTF creation for: {genome}"
echo "End time: $(date)"
"""

        with open(log[0], 'a') as log_file:
            log_file.write(f"Submitting transMap unfiltered GTF job for {genome}...\n")
            run_or_submit(
                script_content,
                job_script,
                [output.gtf],
                log_file,
                "transmap_unfiltered_gtf",
                max_wait_s=timeout_s("transmap_unfiltered_gtf")
            )

rule minimap2_bam:
    """
    Generates BAM files using minimap2 alignment between target and query genomes.
    This creates alignments that will be used to generate chains.
    """
    input:
        target_fa=f"{config['work_dir']}/genome_files/{{genome}}.fa",
        query_gp=f"{config['work_dir']}/reference/{config['ref_genome']}.gp",
        query_fa=f"{config['work_dir']}/genome_files/{config['ref_genome']}.fa"
    output:
        bam=maybe_temp(f"{config['work_dir']}/chaining_bam/{{genome}}/{config['ref_genome']}-{{genome}}.bam"),
        bam_bai=maybe_temp(f"{config['work_dir']}/chaining_bam/{{genome}}/{config['ref_genome']}-{{genome}}.bam.bai"),
    wildcard_constraints:
        genome = ANNOTATION_GENOME_WC
    params:
        work_dir=config['work_dir'],
        ref_genome=config['ref_genome']
    threads: 1 if IS_CLUSTER else get_local_res("minimap2_bam", "threads")
    resources:
        mem_gb=snk_mem_gb("minimap2_bam"),
        time_h=snk_time_h("minimap2_bam"),
        job_id=lambda wildcards, attempt: f"minimap2-bam-{wildcards.genome}-{attempt}"
    log:
        f"{config['work_dir']}/logs/minimap2_bam/{{genome}}.log"
    run:
        import os
        import subprocess
        import time

        work_dir = config['work_dir']
        genome = wildcards.genome
        job_script = f"{work_dir}/chaining_bam/{genome}_minimap2_job.sh"

        # Create output directory
        os.makedirs(f"{work_dir}/chaining_bam/{genome}", exist_ok=True)

        script_content = build_sbatch_header(
            "minimap2_bam",
            f"minimap2-{genome}",
            f"{work_dir}/logs/minimap2_bam/{genome}_slurm.out",
            f"{work_dir}/logs/minimap2_bam/{genome}_slurm.err"
        ) + f"""
echo "Starting minimap2 alignment for: {genome}"
echo "Job ID: ${{SLURM_JOB_ID:-${{JOB_ID:-$$}}}}"
echo "Start time: $(date)"

# Run minimap2 to align query (reference) to target genome
minimap2 -ax asm5 -t {job_cpus('minimap2_bam', threads)} \\
    {input.target_fa} {input.query_fa} | \\
samtools view -bS - | \\
samtools sort -o {output.bam} -

# Index the BAM file
samtools index {output.bam}

echo "Completed minimap2 alignment for: {genome}"
echo "End time: $(date)"
"""

        with open(log[0], 'a') as log_file:
            log_file.write(f"Submitting minimap2 BAM generation job for {genome}...\n")
            run_or_submit(
                script_content,
                job_script,
                [output.bam, output.bam_bai],
                log_file,
                "minimap2_bam",
                max_wait_s=timeout_s("minimap2_bam")
            )

rule bam_to_chain:
    """
    Converts BAM files to chain files using bamToPsl and axtChain.
    Also generates net files using chainSort and chainNet.
    """
    input:
        bam=f"{config['work_dir']}/chaining_bam/{{genome}}/{config['ref_genome']}-{{genome}}.bam",
        bam_bai=f"{config['work_dir']}/chaining_bam/{{genome}}/{config['ref_genome']}-{{genome}}.bam.bai",
        target_2bit=f"{config['work_dir']}/genome_files/{{genome}}.2bit",
        query_2bit=f"{config['work_dir']}/genome_files/{config['ref_genome']}.2bit",
        target_sizes=f"{config['work_dir']}/genome_files/{{genome}}.chrom.sizes",
        query_sizes=f"{config['work_dir']}/genome_files/{config['ref_genome']}.chrom.sizes"
    output:
        chain=f"{config['work_dir']}/chaining_bam/{{genome}}/{config['ref_genome']}-{{genome}}.chain",
        net=f"{config['work_dir']}/chaining_bam/{{genome}}/{config['ref_genome']}-{{genome}}.net"
    wildcard_constraints:
        genome = ANNOTATION_GENOME_WC
    params:
        work_dir=config['work_dir'],
        ref_genome=config['ref_genome']
    threads: 1 if IS_CLUSTER else get_local_res("bam_to_chain", "threads")
    resources:
        mem_gb=snk_mem_gb("bam_to_chain"),
        time_h=snk_time_h("bam_to_chain"),
        job_id=lambda wildcards, attempt: f"bam-to-chain-{wildcards.genome}-{attempt}"
    log:
        f"{config['work_dir']}/logs/bam_to_chain/{{genome}}.log"
    run:
        import os
        import subprocess
        import time

        work_dir = config['work_dir']
        genome = wildcards.genome
        job_script = f"{work_dir}/chaining_bam/{genome}_bam_to_chain_job.sh"

        script_content = build_sbatch_header(
            "bam_to_chain",
            f"bam-to-chain-{genome}",
            f"{work_dir}/logs/bam_to_chain/{genome}_slurm.out",
            f"{work_dir}/logs/bam_to_chain/{genome}_slurm.err"
        ) + f"""
echo "Starting BAM to chain conversion for: {genome}"
echo "Job ID: ${{SLURM_JOB_ID:-${{JOB_ID:-$$}}}}"
echo "Start time: $(date)"

# Check if BAM file exists and has alignments
if [ ! -f {input.bam} ]; then
    echo "ERROR: BAM file does not exist: {input.bam}"
    exit 1
fi

BAM_COUNT=$(samtools view -c {input.bam} 2>/dev/null || echo "0")
echo "BAM file has $BAM_COUNT alignments"

if [ "$BAM_COUNT" -eq "0" ]; then
    echo "ERROR: BAM file is empty or has no alignments!"
    exit 1
fi

# Convert BAM to PSL and then to chain
# Note: target_asm = {genome} (target), query_asm = {config['ref_genome']} (reference/query)
# Pass BAM file directly to bamToPsl (matching original bam-to-bigchain script)
bamToPsl -nohead {input.bam} stdout | \\
axtChain -linearGap=medium -psl stdin {input.target_2bit} {input.query_2bit} {output.chain}

# Sort chains and create net (note: -wholeChains removed as per user request)
chainSort {output.chain} stdout | \\
chainNet -inclHap stdin \\
    {input.target_sizes} {input.query_sizes} \\
    {output.net} /dev/null

echo "Completed BAM to chain conversion for: {genome}"
echo "End time: $(date)"
"""

        with open(log[0], 'a') as log_file:
            log_file.write(f"Submitting BAM to chain conversion job for {genome}...\n")
            run_or_submit(
                script_content,
                job_script,
                [output.chain, output.net],
                log_file,
                "bam_to_chain",
                max_wait_s=timeout_s("bam_to_chain")
            )

rule transmap_pairwise_map_psl:
    """
    Runs transMap on BAM-based chains to map reference PSL alignments to target genome.
    Similar to transmap_map_psl but uses chains generated from BAM files.
    """
    input:
        target_2bit=f"{config['work_dir']}/genome_files/{{genome}}.2bit",
        chain_file=f"{config['work_dir']}/chaining_bam/{{genome}}/{config['ref_genome']}-{{genome}}.chain",
        ref_psl=f"{config['work_dir']}/reference/{config['ref_genome']}.psl",
        ref_fa=f"{config['work_dir']}/reference/{config['ref_genome']}.fa",
        ref_gp=f"{config['work_dir']}/reference/{config['ref_genome']}.gp"
    wildcard_constraints:
        genome = ANNOTATION_GENOME_WC
    output:
        tm_psl=f"{config['work_dir']}/transMap_pairwise/{{genome}}.psl",
        tm_gp=f"{config['work_dir']}/transMap_pairwise/{{genome}}.gp"
    threads: 1 if IS_CLUSTER else get_local_res("transmap_pairwise_map_psl", "threads")
    resources:
        mem_gb=snk_mem_gb("transmap_pairwise_map_psl"),
        time_h=snk_time_h("transmap_pairwise_map_psl"),
        job_id=lambda wildcards, attempt: f"transmap-bam-map-{wildcards.genome}-{attempt}"
    log:
        f"{config['work_dir']}/logs/transmap_pairwise_map/{{genome}}.log"
    run:
        import os
        import subprocess
        import time

        work_dir = config['work_dir']
        genome = wildcards.genome
        job_script = f"{work_dir}/transMap_pairwise/{genome}_map_job.sh"

        # Create output directory
        os.makedirs(f"{work_dir}/transMap_pairwise", exist_ok=True)

        script_content = build_sbatch_header(
            "transmap_pairwise_map_psl",
            f"transmap-{wildcards.genome}",
            f"{work_dir}/logs/transmap_pairwise_map/{wildcards.genome}_slurm.out",
            f"{work_dir}/logs/transmap_pairwise_map/{wildcards.genome}_slurm.err"
        ) + f"""
echo "Starting transMap BAM-based PSL mapping for: {genome}"
echo "Job ID: ${{SLURM_JOB_ID:-${{JOB_ID:-$$}}}}"
echo "Start time: $(date)"

# Run pslMap, trying both normal and -swapMap in case chain is reversed
(pslMap -chainMapFile {input.ref_psl} {input.chain_file} stdout || \\
 pslMap -swapMap -chainMapFile {input.ref_psl} {input.chain_file} stdout) | \\
pslMapPostChain stdin stdout | \\
sort --parallel={job_cpus('transmap_pairwise_map_psl', threads)} -k14,14 -k16,16n | \\
pslRecalcMatch stdin {input.target_2bit} {input.ref_fa} stdout | \\
sort --parallel={job_cpus('transmap_pairwise_map_psl', threads)} -k10,10 > {output.tm_psl} 2> {log[0]}

# Convert the raw PSL to GenePred
transMapPslToGenePred -nonCodingGapFillMax=80 -codingGapFillMax=50 \\
    {input.ref_gp} {output.tm_psl} {output.tm_gp} 2>> {log[0]}
{restore_introns_cmd(input.ref_psl, output.tm_psl, output.tm_gp)} 2>> {log[0]}

echo "Completed transMap BAM-based PSL mapping for: {genome}"
echo "End time: $(date)"
"""

        with open(log[0], 'a') as log_file:
            log_file.write(f"Submitting transMap BAM-based PSL mapping job for {genome}...\n")
            run_or_submit(
                script_content,
                job_script,
                [output.tm_psl, output.tm_gp],
                log_file,
                "transmap_pairwise_map_psl",
                max_wait_s=timeout_s("transmap_pairwise_map_psl")
            )

rule transmap_pairwise_span_cap:
    """Drop pairwise transMap rows whose span exceeds N× the reference transcript.

    Consensus reads the unfiltered pairwise GP so extra CNV copies survive
    overlapping-gene collapse. That file also contains tandem-array fusions
    (TSPY 30×). Cap those here; leave compact extras (AMY) alone.
    """
    input:
        tm_gp=f"{config['work_dir']}/transMap_pairwise/{{genome}}.gp",
        ref_gp=f"{config['work_dir']}/reference/{config['ref_genome']}.gp"
    output:
        gp=f"{config['work_dir']}/transMap_pairwise/{{genome}}_span_capped.gp",
        metrics_json=f"{config['work_dir']}/transMap_pairwise/{{genome}}_span_capped.json"
    wildcard_constraints:
        genome = ANNOTATION_GENOME_WC
    params:
        max_ref_span=rcfg("tm_max_ref_span", 5),
        script="cat.filter_transmap"
    log:
        f"{config['work_dir']}/logs/transmap_pairwise_span_cap/{{genome}}.log"
    resources:
        mem_gb=4,
        time_h=1,
        job_id=lambda wildcards, attempt: f"tm-span-cap-{wildcards.genome}-{attempt}"
    shell:
        """
        python -m {params.script} --span-cap-only \
            --tm-gp {input.tm_gp} \
            --ref-gp {input.ref_gp} \
            --filtered-gp {output.gp} \
            --metrics-json {output.metrics_json} \
            --max-ref-span {params.max_ref_span} \
            > {log} 2>&1
        """

rule transmap_pairwise_filter:
    """
    Filters transMap results from BAM-based chains using the same filtering logic
    as the standard transMap filtering.
    """
    input:
        # Wait for init_target_genome_database: it (re)creates this DB file, and Snakemake
        # deletes a job's output before running it, so a write made earlier is lost.
        # ancient(): the DB is a shared mutable container; its mtime is not a rerun trigger.
        genome_db=ancient(f"{config['work_dir']}/databases/{{genome}}.db"),
        tm_psl=f"{config['work_dir']}/transMap_pairwise/{{genome}}.psl",
        tm_gp=f"{config['work_dir']}/transMap_pairwise/{{genome}}.gp",
        ref_psl=f"{config['work_dir']}/reference/{config['ref_genome']}.psl",
        ref_db=f"{config['work_dir']}/databases/{config['ref_genome']}.db",
        annotation_gp=f"{config['work_dir']}/reference/{config['ref_genome']}.gp"
    output:
        filtered_psl=f"{config['work_dir']}/transMap_pairwise/{{genome}}_filtered.psl",
        filtered_gp=f"{config['work_dir']}/transMap_pairwise/{{genome}}_filtered.gp",
        metrics_json=f"{config['work_dir']}/transMap_pairwise/{{genome}}_filter_tm_metrics.json",
        resolved_df=temp(f"{config['work_dir']}/transMap_pairwise/{{genome}}_resolved_df.pkl")
    wildcard_constraints:
        genome = ANNOTATION_GENOME_WC
    params:
        db_path=f"{config['work_dir']}/databases/{{genome}}.db",
        restore_introns=lambda wc, input, output: restore_introns_cmd(input.ref_psl, output.filtered_psl, output.filtered_gp),
        global_near_best=config.get("tm_global_near_best", 0.1),
        filter_overlapping_genes="--filter-overlapping-genes" if cfg_bool(config.get("tm_filter_overlapping", True)) else "",
        overlapping_ignore_bases=config.get("tm_overlapping_ignore_bases", 0),
        script="cat.filter_transmap"
    log:
        f"{config['work_dir']}/logs/transmap_pairwise_filter/{{genome}}.log"
    resources:
        mem_gb=snk_mem_gb("transmap_pairwise_filter"),

        time_h=4,
        job_id=lambda wildcards, attempt: f"tm-bam-filter-{wildcards.genome}-{attempt}"
    shell:
        """
        python -m {params.script} \
            --tm-psl {input.tm_psl} \
            --ref-psl {input.ref_psl} \
            --tm-gp {input.tm_gp} \
            --db-path {input.ref_db} \
            --filtered-psl {output.filtered_psl} \
            --filtered-gp {output.filtered_gp} \
            --metrics-json {output.metrics_json} \
            --resolved-df {output.resolved_df} \
            --global-near-best {params.global_near_best} \
            {params.filter_overlapping_genes} \
            --overlapping-ignore-bases {params.overlapping_ignore_bases} \
            > {log} 2>&1
        
        # Recalculate GenePred after filtering
        transMapPslToGenePred -nonCodingGapFillMax=80 -codingGapFillMax=50 {input.annotation_gp} {output.filtered_psl} {output.filtered_gp}
        {params.restore_introns}
        
        # Store resolved dataframe in database
        python3 - <<PY
import pandas as pd
from tools.sqlInterface import TmPwFilterEval
from tools.sqlite import write_dataframes
table = TmPwFilterEval.__tablename__
genome_db="{params.db_path}"
res_df = pd.read_pickle("{output.resolved_df}")
write_dataframes(genome_db, [(table, res_df)])
PY
        """

rule generate_hints:
    input:
        fasta = f"{WORK_DIR}/genome_files/{{genome}}.fa",
        bams = lambda wc: config.get("transcriptomic_data", {}).get(wc.genome, {}).get("bam", []),
        intron_bams = lambda wc: config.get("transcriptomic_data", {}).get(wc.genome, {}).get("intronbam", []),
        iso_bams = lambda wc: config.get("transcriptomic_data", {}).get(wc.genome, {}).get("isoseq_bam", []),
        annotation_gp = lambda wc: [p] if (p := config.get("transcriptomic_data", {}).get(wc.genome, {}).get("annotation")) else [],
        protein_fasta = lambda wc: [p] if (p := config.get("transcriptomic_data", {}).get(wc.genome, {}).get("protein_fasta")) else [],
        setup_done = rules.setup_pipeline_directories.output.setup_done,
    output:
        hints = f"{WORK_DIR}/hints_database/{{genome}}_extrinsic_hints.gff"
    wildcard_constraints:
        # Only run if there are rnaseq_genomes or isoseq_genomes provided in the input YAML
        genome = f"({'|'.join(RNASEQ_GENOMES + ISOSEQ_GENOMES)})" if (RNASEQ_GENOMES + ISOSEQ_GENOMES) else "never_match"
    params:
        bams_arg = lambda wildcards, input: f"--bams {' '.join(input.bams)}" if input.bams else "",
        intron_bams_arg = lambda wildcards, input: f"--intron_bams {' '.join(input.intron_bams)}" if input.intron_bams else "",
        iso_bams_arg = lambda wildcards, input: f"--iso_bams {' '.join(input.iso_bams)}" if input.iso_bams else "",
        annotation_arg = lambda wildcards, input: f"--annotation_gp {input.annotation_gp[0]}" if input.annotation_gp else "",
        protein_arg = lambda wildcards, input: f"--protein_fasta {input.protein_fasta[0]}" if input.protein_fasta else "",
        slurm_memory = lambda wc: int(get_res("generate_hints", "mem").rstrip("G")),
        slurm_cpus = lambda wc: get_res("generate_hints", "cpus"),
        slurm_time = lambda wc: get_res("generate_hints", "time"),
        slurm_partition = lambda wc: _slurm_partition("generate_hints"),
        slurm_max_jobs = lambda wc: get_res("generate_hints", "max_concurrent_jobs"),
        jobStore = f"{WORK_DIR}/toil_job_stores/{{genome}}_hints",
        workDir = WORK_DIR,
        use_cluster = IS_CLUSTER,
        execution_mode = EXECUTION_MODE,
        exclude_nodes = _slurm_exclude(),
        module_load = _slurm_module(),
        sge_parallel_env = config.get('cluster', {}).get('sge', {}).get('parallel_env', 'smp'),
        sge_memory_flag = config.get('cluster', {}).get('sge', {}).get('memory_flag', 'h_vmem')
    threads: 1 if IS_CLUSTER else get_local_res("generate_hints", "threads")
    resources:
        mem_gb=snk_mem_gb("generate_hints"),
        time_h=snk_time_h("generate_hints"),
        job_id=lambda wildcards, attempt: f"hints-{wildcards.genome}-{attempt}"
    log:
        f"{WORK_DIR}/logs/generate_hints/{{genome}}.log"
    shell:
        r"""
        if [ "{params.use_cluster}" = "True" ]; then
            echo "Using {params.execution_mode}-based parallel hints generation for {wildcards.genome}" > {log}
            # Module form required so Toil can reload jobs from the `cat` package.
            python -m cat.hints_db \
              --mode cluster \
              --execution_mode {params.execution_mode} \
              --exclude_nodes "{params.exclude_nodes}" \
              --module_load "{params.module_load}" \
              --sge_parallel_env {params.sge_parallel_env} \
              --sge_memory_flag {params.sge_memory_flag} \
              --genome {wildcards.genome} \
              --fasta {input.fasta} \
              {params.bams_arg} \
              {params.intron_bams_arg} \
              {params.iso_bams_arg} \
              {params.annotation_arg} \
              {params.protein_arg} \
              --hints_out {output.hints} \
              --slurm_memory {params.slurm_memory} \
              --slurm_cpus {params.slurm_cpus} \
              --slurm_time {params.slurm_time} \
              --slurm_partition "{params.slurm_partition}" \
              --slurm_max_jobs {params.slurm_max_jobs} >> {log} 2>&1
        else
            echo "Using local hints generation for {wildcards.genome}" > {log}
            mkdir -p "$(dirname {params.jobStore})"
            rm -rf {params.jobStore}
            TOIL_WORKDIR="${{TMPDIR:-/tmp}}"
            mkdir -p "$TOIL_WORKDIR"
            python -m cat.hints_db \
              --mode toil \
              --genome {wildcards.genome} \
              --fasta {input.fasta} \
              {params.bams_arg} \
              {params.intron_bams_arg} \
              {params.iso_bams_arg} \
              {params.annotation_arg} \
              {params.protein_arg} \
              --hints_out {output.hints} \
              --batchSystem single_machine \
              --maxCores {threads} \
              --maxMemory {resources.mem_gb}G \
              --workDir "$TOIL_WORKDIR" \
              {params.jobStore} >> {log} 2>&1
        fi
        """

rule build_db:
    input:
        fastas=expand(f"{config['work_dir']}/genome_files/{{genome}}.fa", genome=TARGET_GENOMES),
        # Only include hints if there are rnaseq_genomes or isoseq_genomes provided in the input YAML
        hints=expand(f"{config['work_dir']}/hints_database/{{genome}}_extrinsic_hints.gff", genome=RNASEQ_GENOMES + ISOSEQ_GENOMES) if (RNASEQ_GENOMES + ISOSEQ_GENOMES) else []
    output:
        done=touch(f"{config['work_dir']}/hints_database/hints.db.done"),
        hints_db=f"{config['work_dir']}/hints_database/hints.db"
    priority: 100  # High priority to unblock augustus
    resources:
        mem_gb=snk_mem_gb("build_db"),

        time_h=2,
        job_id="build-hints-db"
    log:
        f"{config['work_dir']}/logs/build_db/hints.log"
    run:
        base_cmd = f"load2sqlitedb --noIdx --clean --dbaccess={output.hints_db}"

        # Load each genome's data
        for i, genome in enumerate(TARGET_GENOMES):
            fasta = input.fastas[i]
            
            shell(f"echo 'Loading sequence for {genome}' >> {log}; "
                  f"{base_cmd} --species={genome} {fasta} 2>> {log}")

        # Only load hints if there are rnaseq or isoseq genomes
        if RNASEQ_GENOMES + ISOSEQ_GENOMES:
            for i, genome in enumerate(RNASEQ_GENOMES + ISOSEQ_GENOMES):
                hints_file = input.hints[i]
                
                if os.path.getsize(hints_file) > 0:
                    shell(f"echo 'Loading hints for {genome}' >> {log}; "
                          f"{base_cmd} --species={genome} {hints_file} 2>> {log}")
                else:
                    shell(f"echo 'No hints to load for {genome}' >> {log}")
        else:
            shell("echo 'No rnaseq or isoseq genomes - skipping hints loading' >> {log}")

        shell("echo 'Indexing database...' >> {log}; "
              "load2sqlitedb --makeIdx --clean --dbaccess={output.hints_db} 2>> {log}")

rule run_chaining_per_genome:
    """
    Submits separate SLURM jobs for each target genome for parallel chaining.
    Each genome gets its own Slurm job, enabling true parallel execution.
    """
    input:
        hal=config['hal'],
        ref_two_bit=f"{config['work_dir']}/genome_files/{config['ref_genome']}.2bit",
        ref_sizes=f"{config['work_dir']}/genome_files/{config['ref_genome']}.chrom.sizes",
        target_two_bits=expand(f"{config['work_dir']}/genome_files/{{genome}}.2bit", genome=ANNOTATION_GENOMES),
        target_sizes=expand(f"{config['work_dir']}/genome_files/{{genome}}.chrom.sizes", genome=ANNOTATION_GENOMES),
        setup_done=rules.setup_pipeline_directories.output.setup_done
    output:
        chains=expand(f"{config['work_dir']}/chaining/{{genome}}/{config['ref_genome']}-{{genome}}.chain", genome=ANNOTATION_GENOMES)
    params:
        ref_genome=config['ref_genome'],
        work_dir=config['work_dir'],
        target_genomes=ANNOTATION_GENOMES,
        target_two_bit_args=lambda wildcards, input: " ".join([f"--target_genome {genome} --target_two_bit {input.target_two_bits[i]} --chain_file {config['work_dir']}/chaining/{genome}/{config['ref_genome']}-{genome}.chain" for i, genome in enumerate(ANNOTATION_GENOMES)])
    log:
        f"{config['work_dir']}/logs/chaining_parallel.log"
    threads: 1 if IS_CLUSTER else get_local_res("run_chaining_per_genome", "threads")
    resources:
        mem_gb=snk_mem_gb("run_chaining_per_genome"),
        time_h=snk_time_h("run_chaining_per_genome"),
        job_id=lambda wildcards, attempt: f"chaining-parallel-submit-{attempt}"
    run:
        import os
        import subprocess
        import time
        import re

        # Get paths and variables
        work_dir = config['work_dir']
        timeout_hours = get_res('run_chaining_per_genome', 'timeout_hours')

        # Create logs directory for per-genome jobs
        os.makedirs(f"{work_dir}/logs/chaining", exist_ok=True)

        def _make_chaining_body(genome, target_two_bit, chain_file):
            """Return the bash body (without SLURM header) for a single genome."""
            return f"""
# Log start time
echo "Starting chaining for genome: {genome}"
echo "Job ID: ${{SLURM_JOB_ID:-${{JOB_ID:-$$}}}}"
echo "Node: $(hostname)"
echo "Start time: $(date)"

# Create output directory and temporary working directory
mkdir -p "{os.path.abspath(os.path.dirname(chain_file))}"
TEMP_DIR="{os.path.abspath(os.path.dirname(chain_file))}/temp_${{SLURM_JOB_ID:-${{JOB_ID:-$$}}}}"
mkdir -p "$TEMP_DIR"
cd "$TEMP_DIR"

# Link/copy input files to temp directory (using absolute paths)
# Use symbolic links for large files to avoid slow copies
echo "Setting up input files..."
ln -s "{os.path.abspath(input.hal)}" hal_file.hal
cp "{os.path.abspath(input.ref_sizes)}" query_sizes.txt
ln -s "{os.path.abspath(input.ref_two_bit)}" query.2bit
ln -s "{os.path.abspath(target_two_bit)}" target.2bit

# Create error log file
touch chaining_errors.log

echo "Processing genome: {genome}"

# Process each chromosome from the reference genome
while read -r chrom size; do
    if [[ -z "$chrom" || -z "$size" ]]; then
        continue
    fi

    echo "Processing chromosome: $chrom ($size bp)"

    # Create BED file for this chromosome
    echo -e "$chrom\\t0\\t$size" > "${{chrom}}.bed"

    # Run halLiftover -> pslPosTarget -> axtChain pipeline
    if halLiftover --outPSL hal_file.hal "{config['ref_genome']}" "${{chrom}}.bed" "{genome}" /dev/stdout 2>> chaining_errors.log | \\
       pslPosTarget /dev/stdin /dev/stdout 2>> chaining_errors.log | \\
       axtChain -psl -verbose=0 -linearGap=medium /dev/stdin target.2bit query.2bit "${{chrom}}.chain" 2>> chaining_errors.log; then
        echo "Successfully processed chromosome $chrom"
    else
        echo "Warning: Failed to process chromosome $chrom, creating empty chain"
        echo "  Check chaining_errors.log for details"
        touch "${{chrom}}.chain"
    fi

    # Clean up BED file
    rm -f "${{chrom}}.bed"

done < query_sizes.txt

# Merge all chromosome chains
echo "Merging chain files for {genome}..."

# Count total and non-empty chain files
total_files=$(find . -maxdepth 1 -name "*.chain" | wc -l)
non_empty_files=$(find . -maxdepth 1 -name "*.chain" -size +0 | wc -l)
empty_files=$((total_files - non_empty_files))

echo "Found $total_files chain files ($non_empty_files non-empty, $empty_files empty)"

# Create file list for chainMergeSort (only non-empty files)
find . -maxdepth 1 -name "*.chain" -size +0 | sort > chain_files.lst

if [[ -s chain_files.lst ]]; then
    echo "Merging $non_empty_files non-empty chain files..."

    # Create temporary directory for chainMergeSort
    mkdir -p temp_merge

    if chainMergeSort -inputList=chain_files.lst -tempDir=temp_merge/ > "{os.path.abspath(chain_file)}"; then
        if [[ -f "{os.path.abspath(chain_file)}" && -s "{os.path.abspath(chain_file)}" ]]; then
            chain_lines=$(wc -l < "{os.path.abspath(chain_file)}")
            echo "Successfully created chain file: {os.path.abspath(chain_file)} ($chain_lines lines)"
        else
            echo "Warning: chainMergeSort produced empty output, creating empty file"
            touch "{os.path.abspath(chain_file)}"
        fi
    else
        echo "Error: chainMergeSort failed, creating empty file"
        touch "{os.path.abspath(chain_file)}"
    fi

    # Clean up temporary directory
    rm -rf temp_merge
else
    echo "Warning: No valid chain files found, creating empty chain file"
    touch "{os.path.abspath(chain_file)}"
fi

# Copy error log to output directory if it has content
if [[ -s chaining_errors.log ]]; then
    cp chaining_errors.log "{os.path.abspath(os.path.dirname(chain_file))}/chaining_errors_{genome}.log"
    echo "Errors logged to chaining_errors_{genome}.log"
fi

# Clean up temporary directory
cd /
rm -rf "$TEMP_DIR"

# Log completion
echo "Completed chaining for genome: {genome}"
echo "End time: $(date)"
"""

        with open(log[0], 'w') as log_file:
            if IS_CLUSTER:
                submitted_jobs = {}
                log_file.write(f"Submitting {len(ANNOTATION_GENOMES)} separate {SCHEDULER.name} jobs for parallel chaining...\n\n")

                for i, genome in enumerate(ANNOTATION_GENOMES):
                    target_two_bit = input.target_two_bits[i]
                    chain_file = f"{work_dir}/chaining/{genome}/{config['ref_genome']}-{genome}.chain"
                    job_script = f"{work_dir}/chaining/chaining_{genome}_job.sh"

                    script_content = build_sbatch_header(
                        "run_chaining_per_genome",
                        f"chain-{genome}",
                        f"{work_dir}/logs/chaining/{genome}_cluster.out",
                        f"{work_dir}/logs/chaining/{genome}_cluster.err"
                    ) + _make_chaining_body(genome, target_two_bit, chain_file)

                    SCHEDULER.write_script(script_content, job_script)
                    try:
                        job_id = SCHEDULER.submit(job_script)
                    except Exception as e:
                        log_file.write(f"Error submitting job for {genome}: {e}\n")
                        raise

                    submitted_jobs[genome] = job_id
                    log_file.write(f"[{i+1}/{len(ANNOTATION_GENOMES)}] Submitted job {job_id} for genome: {genome}\n")

                log_file.write(f"\nAll {len(submitted_jobs)} jobs submitted successfully!\n")
                log_file.write(f"Job IDs: {', '.join(submitted_jobs.values())}\n\n")
                log_file.write(f"Waiting for all jobs to complete (timeout: {timeout_hours} hours)...\n")
                log_file.flush()

                max_wait = timeout_hours * 3600
                check_interval = 30
                elapsed = 0

                while elapsed < max_wait:
                    all_files_exist = all(os.path.exists(cf) for cf in output.chains)

                    if all_files_exist:
                        log_file.write(f"All chaining jobs completed successfully after {elapsed//60} minutes!\n")
                        log_file.write("\nChain file summary:\n")
                        for genome, cf in zip(ANNOTATION_GENOMES, output.chains):
                            if os.path.exists(cf):
                                size = os.path.getsize(cf)
                                log_file.write(f"  {genome}: {size:,} bytes\n")
                        log_file.flush()
                        break

                    completed_files = sum(1 for cf in output.chains if os.path.exists(cf))
                    if elapsed % 300 == 0 and elapsed > 0:
                        log_file.write(f"  Progress: {completed_files}/{len(output.chains)} genomes completed ({elapsed//60} min elapsed)\n")
                        log_file.flush()

                    time.sleep(check_interval)
                    elapsed += check_interval
                else:
                    failed = [g for g, cf in zip(ANNOTATION_GENOMES, output.chains) if not os.path.exists(cf)]
                    log_file.write(f"\nTimeout reached after {timeout_hours} hours!\n")
                    if failed:
                        log_file.write(f"Failed/Incomplete: {', '.join(failed)}\n")
                    log_file.flush()
                    raise Exception(f"Chaining jobs timed out. Failed genomes: {', '.join(failed)}")

            else:
                # Local mode: run each genome sequentially
                log_file.write(f"Running chaining locally for {len(ANNOTATION_GENOMES)} genomes...\n\n")

                for i, genome in enumerate(ANNOTATION_GENOMES):
                    target_two_bit = input.target_two_bits[i]
                    chain_file = f"{work_dir}/chaining/{genome}/{config['ref_genome']}-{genome}.chain"

                    body = _make_chaining_body(genome, target_two_bit, chain_file)
                    # Strip scheduler directive lines (SLURM #SBATCH and SGE #$)
                    # so the body is safe to run via plain bash locally.
                    clean = "\n".join(
                        line for line in body.splitlines()
                        if not line.startswith("#SBATCH") and not line.startswith("#$") and line != "#!/bin/bash"
                    )
                    log_file.write(f"[{i+1}/{len(ANNOTATION_GENOMES)}] Running chaining locally for {genome}...\n")
                    log_file.flush()
                    result = subprocess.run(['bash', '-euo', 'pipefail', '-c', clean])
                    if result.returncode != 0:
                        raise Exception(f"Local chaining failed for {genome} (rc={result.returncode})")
                    log_file.write(f"  Completed {genome}\n")

                log_file.write(f"\nAll {len(ANNOTATION_GENOMES)} genomes chained successfully.\n")

def get_stringtie_bams(wildcards):
    genome_config = config.get("transcriptomic_data", {}).get(wildcards.genome, {})
    sr_bams = genome_config.get("intronbam", []) or genome_config.get("bam", [])
    lr_bams = genome_config.get("isoseq_bam", [])
    return {"sr": sr_bams, "lr": lr_bams}

rule stringtie_merge_bams:
    """
    Merges multiple short-read and long-read BAMs into one file each.
    If only one BAM exists, it is copied. If none exist, an empty file is touched.
    """
    input:
        # Use the helper function to dynamically get lists of BAMs
        unpack(get_stringtie_bams)
    output:
        sr_merged=maybe_temp(f"{config['work_dir']}/stringtie/{{genome}}_short_read_merged.bam"),
        lr_merged=maybe_temp(f"{config['work_dir']}/stringtie/{{genome}}_long_read_merged.bam")
    log:
        f"{config['work_dir']}/logs/stringtie_merge/{{genome}}.log"
    threads: 1 if IS_CLUSTER else get_local_res("stringtie_merge", "threads")
    resources:
        mem_gb=snk_mem_gb("stringtie_merge"),
        time_h=snk_time_h("stringtie_merge"),
        job_id=lambda wildcards, attempt: f"stringtie-merge-{wildcards.genome}-{attempt}"
    run:
        work_dir = config['work_dir']
        genome = wildcards.genome
        job_script = f"{work_dir}/stringtie/{genome}_merge_job.sh"

        merge_cpus = job_cpus("stringtie_merge", threads)

        def _merge_cmd(bams, out):
            bams = list(bams)
            if len(bams) > 1:
                return f"samtools merge -f -@ {merge_cpus} {out} {' '.join(bams)} >> {log[0]} 2>&1"
            elif len(bams) == 1:
                return f"cp {bams[0]} {out} >> {log[0]} 2>&1"
            return f"touch {out}"

        script_content = build_sbatch_header(
            "stringtie_merge",
            f"strg-merge-{genome}",
            f"{work_dir}/logs/stringtie_merge/{genome}_slurm.out",
            f"{work_dir}/logs/stringtie_merge/{genome}_slurm.err",
        ) + f"""
echo "Merging StringTie BAMs for {genome}" >> {log[0]}
{_merge_cmd(input.sr, output.sr_merged)}
{_merge_cmd(input.lr, output.lr_merged)}
echo "Done merging BAMs for {genome}" >> {log[0]}
"""

        with open(log[0], 'a') as log_file:
            log_file.write(f"Submitting StringTie BAM merge job for {genome}...\n")
            run_or_submit(
                script_content,
                job_script,
                [output.sr_merged, output.lr_merged],
                log_file,
                "stringtie_merge",
                max_wait_s=timeout_s("stringtie_merge"),
            )

rule stringtie_sort_bams:
    """Sorts the merged BAMs in preparation for StringTie."""
    input:
        # Use a wildcard to handle both short and long read types
        bam=f"{config['work_dir']}/stringtie/{{genome}}_{{type}}_read_merged.bam"
    output:
        bam=maybe_temp(f"{config['work_dir']}/stringtie/{{genome}}_{{type}}_read_merged_sorted.bam")
    log:
        f"{config['work_dir']}/logs/stringtie_sort/{{genome}}_{{type}}.log"
    threads: 1 if IS_CLUSTER else get_local_res("stringtie_sort", "threads")
    resources:
        mem_gb=snk_mem_gb("stringtie_sort"),
        time_h=snk_time_h("stringtie_sort"),
        job_id=lambda wildcards, attempt: f"stringtie-sort-{wildcards.genome}-{wildcards.type}-{attempt}"
    run:
        work_dir = config['work_dir']
        genome = wildcards.genome
        rtype = wildcards.type
        job_script = f"{work_dir}/stringtie/{genome}_{rtype}_sort_job.sh"
        cpus = job_cpus("stringtie_sort", threads)

        script_content = build_sbatch_header(
            "stringtie_sort",
            f"strg-sort-{genome}-{rtype}",
            f"{work_dir}/logs/stringtie_sort/{genome}_{rtype}_slurm.out",
            f"{work_dir}/logs/stringtie_sort/{genome}_{rtype}_slurm.err",
        ) + f"""
# Only sort if the input file is not empty
if [ -s {input.bam} ]; then
    samtools sort -@ {cpus} {input.bam} -o {output.bam} >> {log[0]} 2>&1
else
    touch {output.bam}
fi
"""

        with open(log[0], 'a') as log_file:
            log_file.write(f"Submitting StringTie sort job for {genome} ({rtype})...\n")
            run_or_submit(
                script_content,
                job_script,
                [output.bam],
                log_file,
                "stringtie_sort",
                max_wait_s=timeout_s("stringtie_sort"),
            )

rule stringtie_run:
    """
    Runs StringTie itself. The command is chosen based on whether
    short-read, long-read, or both types of evidence are available.
    Uses --mix when both data types are present.
    """
    input:
        sr_sorted=f"{config['work_dir']}/stringtie/{{genome}}_short_read_merged_sorted.bam",
        lr_sorted=f"{config['work_dir']}/stringtie/{{genome}}_long_read_merged_sorted.bam"
    output:
        temp_gtf=maybe_temp(f"{config['work_dir']}/stringtie/{{genome}}_temp_stringtie.gtf")
    log:
        f"{config['work_dir']}/logs/stringtie_run/{{genome}}.log"
    threads: 1 if IS_CLUSTER else get_local_res("stringtie_run", "threads")
    resources:
        mem_gb=snk_mem_gb("stringtie_run"),
        time_h=snk_time_h("stringtie_run"),
        job_id=lambda wildcards, attempt: f"stringtie-run-{wildcards.genome}-{attempt}"
    run:
        work_dir = config['work_dir']
        genome = wildcards.genome
        job_script = f"{work_dir}/stringtie/{genome}_run_job.sh"
        cpus = job_cpus("stringtie_run", threads)

        sr_exists = os.path.getsize(input.sr_sorted) > 0
        lr_exists = os.path.getsize(input.lr_sorted) > 0

        if sr_exists and lr_exists:
            strg_cmd = f"stringtie --mix -o {output.temp_gtf} -p {cpus} {input.sr_sorted} {input.lr_sorted}"
        elif lr_exists:
            strg_cmd = f"stringtie -L -o {output.temp_gtf} -p {cpus} {input.lr_sorted}"
        elif sr_exists:
            strg_cmd = f"stringtie -o {output.temp_gtf} -p {cpus} {input.sr_sorted}"
        else:
            strg_cmd = f"touch {output.temp_gtf}"

        script_content = build_sbatch_header(
            "stringtie_run",
            f"strg-run-{genome}",
            f"{work_dir}/logs/stringtie_run/{genome}_slurm.out",
            f"{work_dir}/logs/stringtie_run/{genome}_slurm.err",
        ) + f"""
echo "Running StringTie for {genome}" >> {log[0]}
{strg_cmd} >> {log[0]} 2>&1
echo "StringTie completed for {genome}" >> {log[0]}
"""

        with open(log[0], 'a') as log_file:
            log_file.write(f"Submitting StringTie run job for {genome}...\n")
            run_or_submit(
                script_content,
                job_script,
                [output.temp_gtf],
                log_file,
                "stringtie_run",
                max_wait_s=timeout_s("stringtie_run"),
            )

if BUILD_PROTEIN_DB:
    rule build_protein_db:
        """
        Assemble the multi-species protein database used by miniprot/augMP from
        UniProt reference proteomes named in config['protein_db'] -- by species,
        by taxon id, and/or by clade (genus/family; one proteome per member
        species, best BUSCO first) -- plus an optional local base_fasta. Runs once
        on the controller node (it needs outbound internet); per-proteome downloads
        are cached next to the output so reruns are fast. Its output is the miniprot
        protein input for every genome.
        """
        output:
            fasta=PROTEIN_FASTA
        params:
            species=_PROTEIN_DB_CFG.get("species", []),
            taxa=_PROTEIN_DB_CFG.get("taxa", []),
            clades=_PROTEIN_DB_CFG.get("clades", []),
            max_per_clade=_PROTEIN_DB_CFG.get("max_per_clade", 25),
            clade_include_other=_PROTEIN_DB_CFG.get("clade_include_other", False),
            base_fasta=_PROTEIN_DB_CFG.get("base_fasta", ""),
            extra_fastas=_PROTEIN_DB_CFG.get("extra_fastas") or [],
            min_len=_PROTEIN_DB_CFG.get("min_len", 20),
            dedup=_PROTEIN_DB_CFG.get("dedup", True),
            script=str(CAT2_ROOT / "scripts" / "build_protein_db.py"),
        log:
            f"{config['work_dir']}/logs/build_protein_db.log"
        resources:
            mem_gb=snk_mem_gb("build_protein_db"),
            time_h=snk_time_h("build_protein_db"),
            job_id=lambda wildcards, attempt: f"build-protein-db-{attempt}"
        run:
            import shlex
            args = ["python3", params.script, "--out", output.fasta]
            for s in (params.species or []):
                args += ["--species", str(s)]
            for t in (params.taxa or []):
                args += ["--taxa", str(t)]
            for c in (params.clades or []):
                args += ["--clades", str(c)]
            args += ["--max-per-clade", str(params.max_per_clade)]
            if params.clade_include_other:
                args += ["--clade-include-other"]
            if params.base_fasta:
                args += ["--base-fasta", str(params.base_fasta)]
            for ef in params.extra_fastas:
                args += ["--extra-fasta", str(ef)]
            args += ["--min-len", str(params.min_len)]
            if not params.dedup:
                args += ["--no-dedup"]
            cmd = " ".join(shlex.quote(a) for a in args)
            shell("mkdir -p $(dirname {log[0]})")
            shell(cmd + " > {log[0]} 2>&1")

rule run_miniprot:
    """
    Submits miniprot as a SLURM job to align a protein reference set against a
    target genome (PAF). Runs minisplice predict first to generate splice-site
    scores. Hints for augMP are derived later from the converted genePred
    (``miniprot_gp_to_hints``), so a hints-conversion glitch cannot delete the
    expensive PAF and we do not run a second full miniprot ``--gtf`` pass.
    When minisplice_parallel is enabled (default), minisplice runs one task per
    chromosome and merges the TSV scores before miniprot.
    """
    input:
        genome_fasta=f"{config['work_dir']}/genome_files/{{genome}}.fa",
        genome_index=f"{config['work_dir']}/genome_files/{{genome}}.mpi",
        chrom_sizes=f"{config['work_dir']}/genome_files/{{genome}}.chrom.sizes",
        protein_ref=lambda wc: protein_fasta_for(wc.genome),
        minisplice_model=config["minisplice_model"],
        minisplice_calibration=config["minisplice_calibration"]
    output:
        paf=f"{config['work_dir']}/miniprot/{{genome}}_miniprot.paf",
    wildcard_constraints:
        genome = AUGMP_GENOME_WC
    priority: 90  # High priority to unblock augustus
    log:
        f"{config['work_dir']}/logs/miniprot/{{genome}}.log"
    params:
        max_intron=lambda wildcards: get_miniprot_opt("max_intron"),
    threads: 1 if IS_CLUSTER else get_local_res("run_miniprot", "threads")
    resources:
        mem_gb=snk_mem_gb("run_miniprot"),
        time_h=snk_time_h("run_miniprot"),
        job_id=lambda wildcards, attempt: f"miniprot-submit-{wildcards.genome}-{attempt}"
    run:
        work_dir = config['work_dir']
        genome = wildcards.genome
        job_script = f"{work_dir}/miniprot/{genome}_miniprot_job.sh"
        miniprot_cpus = job_cpus("run_miniprot", threads)
        splice_scores = f"{work_dir}/miniprot/{genome}_minisplice_scores.tsv"
        chrom_fa_dir = f"{work_dir}/miniprot/{genome}_minisplice_chrom_fasta"
        chrom_scores_dir = f"{work_dir}/miniprot/{genome}_minisplice_by_chrom"
        minisplice_step = build_minisplice_step(
            work_dir=work_dir,
            genome=genome,
            genome_fasta=input.genome_fasta,
            chrom_sizes=input.chrom_sizes,
            minisplice_model=input.minisplice_model,
            minisplice_calibration=input.minisplice_calibration,
            splice_scores_out=splice_scores,
            log_path=log[0],
            use_slurm_array=IS_CLUSTER,
            cpus=miniprot_cpus,
        )
        timeout_s_val = timeout_s("run_miniprot")
        map_flags = build_miniprot_map_flags(miniprot_cpus)

        script_content = build_sbatch_header(
            "run_miniprot",
            f"miniprot-{genome}",
            f"{work_dir}/logs/miniprot/{genome}_slurm.out",
            f"{work_dir}/logs/miniprot/{genome}_slurm.err"
        ) + minisplice_step + f"""

# Step 1: Run miniprot in PAF mode with splice scores (templates for augMP)
echo "Running miniprot for PAF (templates)..." >> {log[0]}
echo "miniprot map flags: {map_flags}" >> {log[0]}
miniprot {map_flags} --spsc={splice_scores} {input.genome_index} {input.protein_ref} > {output.paf} 2>> {log[0]}
if [[ ! -s {output.paf} ]]; then
    echo "ERROR: miniprot wrote an empty PAF" >> {log[0]}
    exit 1
fi
echo "miniprot PAF ready ($(wc -c < {output.paf}) bytes)" >> {log[0]}
sync {output.paf} || true

# Drop scratch: splice scores and the extra per-chromosome genome copy.
rm -f {splice_scores}
rm -rf {chrom_fa_dir} {chrom_scores_dir}
"""

        with open(log[0], 'a') as log_file:
            log_file.write(f"Submitting miniprot job for {genome}...\n")
            log_file.flush()
            run_or_submit(
                script_content,
                job_script,
                [output.paf],
                log_file,
                "run_miniprot",
                max_wait_s=timeout_s_val
            )

rule run_transcript_map:
    """
    Transcript-level minimap2 mapping (txTM).

    Submits a SLURM job (cluster mode) or runs locally with full resources.
    Config keys under ``config['transcript_map']`` apply **only** to this rule.
    (minimap2 → filtered PSL → genePred here). They do not change transMap,
    miniprot, or other annotation paths.

    Maps reference transcripts directly to each target genome using minimap2
    (splice-aware), converts the alignments to genePredExt using reference-guided
    exon merging, and transfers CDS annotations from the reference GenePred.
    Supports CNV gene annotation via secondary alignments.

    Outputs go to the ``txTM/`` work-dir subdirectory; downstream consensus rules
    pick the same paths up by mode name.
    """
    input:
        ref_tx_fa=f"{config['work_dir']}/reference/{config['ref_genome']}.fa",
        ref_gp=f"{config['work_dir']}/reference/{config['ref_genome']}.gp",
        ref_db=f"{config['work_dir']}/databases/{config['ref_genome']}.db",
        target_fa=f"{config['work_dir']}/genome_files/{{genome}}.fa"
    output:
        gp=f"{config['work_dir']}/txTM/{{genome}}_txTM.gp",
        psl=f"{config['work_dir']}/txTM/{{genome}}_filtered.psl",
        gtf=f"{config['work_dir']}/txTM/{{genome}}_txTM.gtf",
        attrs=f"{config['work_dir']}/txTM/{{genome}}_txTM.gp_attrs",
        dups=f"{config['work_dir']}/txTM/{{genome}}_txTM.duplicates.txt"
    wildcard_constraints:
        genome = TXTM_GENOME_WC
    log:
        f"{config['work_dir']}/logs/transcript_map/{{genome}}.log"
    threads: 1 if IS_CLUSTER else get_local_res("run_txTM", "threads")
    resources:
        mem_gb=snk_mem_gb("run_txTM"),
        time_h=snk_time_h("run_txTM"),
        job_id=lambda wildcards, attempt: f"transcript-map-submit-{wildcards.genome}-{attempt}"
    run:
        import yaml
        from pathlib import Path

        work_dir = config['work_dir']
        genome   = wildcards.genome
        # In run: blocks, `threads` is provided by Snakemake (smk 8+/9); there is
        # no snakemake.threads attribute. Cluster mode uses the rule's cpus
        # request for the submitted job body.
        job_threads = job_cpus("run_txTM", threads)
        job_script = f"{work_dir}/txTM/{genome}_txTM_job.sh"

        Path(f"{work_dir}/txTM").mkdir(parents=True, exist_ok=True)
        cfg_snapshot = f"{work_dir}/txTM/{genome}_txmap_config.yaml"
        with open(cfg_snapshot, 'w') as fh:
            yaml.dump({
                'work_dir': work_dir,
                'ref_genome': config['ref_genome'],
                'txTM_sc': config.get('txTM_sc', 0.80),
                'transcript_map': config.get('transcript_map', {}),
            }, fh)

        script_content = build_sbatch_header(
            "run_txTM",
            f"txTM-{genome}",
            f"{work_dir}/logs/transcript_map/{genome}_slurm.out",
            f"{work_dir}/logs/transcript_map/{genome}_slurm.err"
        ) + f"""
python -m cat.transcript_map_runner \\
    --config {cfg_snapshot} \\
    --genome {genome} \\
    --threads {job_threads} \\
    --log {log[0]} \\
    --output-gp {output.gp} \\
    --output-psl {output.psl} \\
    --output-gtf {output.gtf} \\
    --output-attrs {output.attrs} \\
    --output-dups {output.dups}
"""

        with open(log[0], 'a') as log_file:
            log_file.write(f"Submitting transcript_map job for {genome}...\n")
            run_or_submit(
                script_content,
                job_script,
                [output.gp, output.psl, output.attrs],
                log_file,
                "run_txTM",
                max_wait_s=timeout_s("run_txTM"),
            )


rule liftoff_reference_db:
    """
    gffutils database of the reference GFF3 for Liftoff (-db). Only built when
    liftoff: true; reference prep itself streams the GFF3 and needs no DB.
    """
    input:
        gff3=REF_ANNOTATION
    output:
        gff3_db=f"{config['work_dir']}/reference/{config['ref_genome']}.gff3_db"
    log:
        f"{config['work_dir']}/logs/liftoff/{config['ref_genome']}_gff3_db.log"
    resources:
        mem_gb=16, time_h=2,
        job_id=lambda wildcards, attempt: f"liftoff-ref-db-{attempt}"
    shell:
        "python3 -c 'import gffutils, sys; "
        "gffutils.create_db(sys.argv[1], sys.argv[2], merge_strategy=\"create_unique\", force=True)' "
        "{input.gff3} {output.gff3_db}.tmp > {log} 2>&1 && mv {output.gff3_db}.tmp {output.gff3_db}"


rule run_liftoff:
    """
    Lift reference annotations onto a target genome with Liftoff.

    Only enable via ``liftoff: true`` when the target is another assembly of the
    *same species* (haplotypes / near-identical genomes). Cross-species work
    should use transMap / txTM / augMP instead.

    Tunables (optional config keys):
      liftoff_sc: sequence-identity cutoff (default 0.85)
    """
    input:
        gff3_db=f"{config['work_dir']}/reference/{config['ref_genome']}.gff3_db",
        target_fasta=f"{config['work_dir']}/genome_files/{{genome}}.fa",
        ref_fasta=f"{config['work_dir']}/genome_files/{config['ref_genome']}.fa",
    output:
        gff3=f"{config['work_dir']}/liftoff/{{genome}}_liftoff.gff3",
        unmapped=f"{config['work_dir']}/liftoff/{{genome}}_unmapped_features.txt",
        intermediate_dir=directory(f"{config['work_dir']}/liftoff/{{genome}}_intermediate_files"),
    wildcard_constraints:
        genome = LIFTOFF_GENOME_WC
    log:
        f"{config['work_dir']}/logs/liftoff/{{genome}}.log"
    threads: 1 if IS_CLUSTER else get_local_res("run_liftoff", "threads")
    resources:
        mem_gb=1 if IS_CLUSTER else get_local_res("run_liftoff", "mem_gb"),
        time_h=1 if IS_CLUSTER else get_local_res("run_liftoff", "time_h"),
        job_id=lambda wildcards, attempt: f"liftoff-submit-{wildcards.genome}-{attempt}"
    run:
        import os
        from pathlib import Path

        work_dir = config["work_dir"]
        genome = wildcards.genome
        Path(f"{work_dir}/liftoff").mkdir(parents=True, exist_ok=True)
        job_script = f"{work_dir}/liftoff/{genome}_liftoff_job.sh"
        cpus = job_cpus("run_liftoff", threads)
        liftoff_sc = config.get("liftoff_sc", 0.85)

        script_content = build_sbatch_header(
            "run_liftoff",
            f"liftoff-{genome}",
            f"{work_dir}/logs/liftoff/{genome}_slurm.out",
            f"{work_dir}/logs/liftoff/{genome}_slurm.err",
        ) + f"""
echo "Starting Liftoff for: {genome}"
echo "Job ID: ${{SLURM_JOB_ID:-local}}"
echo "Start time: $(date)"
command -v liftoff >/dev/null 2>&1 || {{
    echo "ERROR: liftoff not on PATH. Install via conda (environment.yaml) or disable liftoff: false." >&2
    exit 1
}}
mkdir -p {work_dir}/liftoff/{genome}_intermediate_files
liftoff -p {cpus} \\
        -sc {liftoff_sc} \\
        -copies \\
        -db {input.gff3_db} \\
        -polish \\
        -dir {work_dir}/liftoff/{genome}_intermediate_files \\
        -u {output.unmapped} \\
        {input.target_fasta} \\
        {input.ref_fasta} \\
        -o {output.gff3}
echo "Completed Liftoff for: {genome}"
echo "End time: $(date)"
"""

        with open(log[0], "a") as log_file:
            log_file.write(f"Submitting Liftoff job for {genome}...\n")
            run_or_submit(
                script_content,
                job_script,
                [output.gff3, output.unmapped],
                log_file,
                "run_liftoff",
                max_wait_s=timeout_s("run_liftoff"),
            )
            # Validate GFF3 header after the job finishes.
            with open(output.gff3, "rb") as fh:
                head = fh.read(2048).decode("utf-8", errors="ignore")
            if "##gff-version 3" not in head.lower():
                raise RuntimeError(
                    f"Liftoff GFF3 for {genome} missing '##gff-version 3' header"
                )


rule liftoff_process_outputs:
    """
    Convert Liftoff GFF3 to GenePred / GTF / attrs (same shape as other modes).
    """
    input:
        gff3=f"{config['work_dir']}/liftoff/{{genome}}_liftoff.gff3",
    output:
        gp=f"{config['work_dir']}/liftoff/{{genome}}_liftoff.gp",
        gtf=f"{config['work_dir']}/liftoff/{{genome}}_liftoff.gtf",
        attrs=f"{config['work_dir']}/liftoff/{{genome}}_liftoff.gp_attrs",
        dups=f"{config['work_dir']}/liftoff/{{genome}}_liftoff.duplicates.txt",
    wildcard_constraints:
        genome = LIFTOFF_GENOME_WC
    log:
        f"{config['work_dir']}/logs/liftoff_process/{{genome}}.log"
    threads: 1 if IS_CLUSTER else get_local_res("liftoff_process_outputs", "threads")
    resources:
        mem_gb=1 if IS_CLUSTER else get_local_res("liftoff_process_outputs", "mem_gb"),
        time_h=1 if IS_CLUSTER else get_local_res("liftoff_process_outputs", "time_h"),
        job_id=lambda wildcards, attempt: f"liftoff-proc-{wildcards.genome}-{attempt}"
    shell:
        r"""
        set -euo pipefail
        fixed_gff3={input.gff3}.fixed
        if python cat/fix_gff3_escape.py {input.gff3} "$fixed_gff3" >> {log} 2>&1 && [ -s "$fixed_gff3" ]; then
            gff3_file=$fixed_gff3
        else
            echo "Warning: escape fixing failed or empty; using original GFF3" >> {log}
            gff3_file={input.gff3}
        fi
        gff3ToGenePred -warnAndContinue -refseqHacks \
            -rnaNameAttr=transcript_id -geneNameAttr=gene_id \
            -attrsOut={output.attrs} "$gff3_file" {output.gp} >> {log} 2>&1
        cut -f1 {output.gp} | sort | uniq -d > {output.dups} 2>> {log} || true
        gffread "$gff3_file" -T -o {output.gtf} 2>> {log}
        rm -f "$fixed_gff3"
        """


rule augustus_extract_coding_gp:
    """
    Extracts only coding transcripts from the filtered transMap genePred.
    This is a pre-processing step for the main Augustus pipeline.
    """
    input:
        filtered_gp=f"{config['work_dir']}/transMap/{{genome}}_filtered.gp"
    output:
        coding_gp=f"{config['work_dir']}/transMap/{{genome}}_coding.gp"
    wildcard_constraints:
        genome = AUGUSTUS_GENOME_WC
    resources:
        mem_gb=snk_mem_gb("augustus_extract_coding_gp"),

        time_h=1,
        job_id=lambda wildcards, attempt: f"extract-coding-{wildcards.genome}-{attempt}"
    shell:
        # A transcript is coding if the CDS start (col 6) != CDS end (col 7)
        "awk '$6 != $7' {input} > {output}"

rule augustus_run_tm_and_tmr:
    """
    Launches the parallel augustus_parallel.py pipeline for genomes with RNA-seq,
    generating both augTM and augTMR outputs using chromosome-based parallelization.
    """
    input:
        script="cat/augustus_parallel.py",
        fasta=f"{config['work_dir']}/genome_files/{{genome}}.fa",
        coding_gp=f"{config['work_dir']}/transMap/{{genome}}_coding.gp",
        filtered_tm_psl=f"{config['work_dir']}/transMap/{{genome}}_filtered.psl",
        ref_psl=f"{config['work_dir']}/reference/{config['ref_genome']}.psl",
        annotation_gp=f"{config['work_dir']}/reference/{config['ref_genome']}.gp",
        hints_db=f"{config['work_dir']}/hints_database/hints.db"
    output:
        tm_gtf=f"{config['work_dir']}/augustus/{{genome}}_augTM.gtf",
        tmr_gtf=f"{config['work_dir']}/augustus/{{genome}}_augTMR.gtf",
        tmr_gtf_done=f"{config['work_dir']}/augustus/{{genome}}_augTMR.gtf.done",
        tm_gtf_done=f"{config['work_dir']}/augustus/{{genome}}_augTM.gtf.done"
    wildcard_constraints:
        # Only run for genomes that have RNA-seq data AND when augustus is enabled
        genome = AUGUSTUS_RNASEQ_GENOME_WC
    params:
        work_dir=config['work_dir'],
        species=config['augustus_species'],
        tm_cfg=config['tm_cfg_path'],
        tmr_cfg=config['tmr_cfg_path'],
        utr=1 if config.get('predict_utr') else 0
    threads: 1 if IS_CLUSTER else get_local_res("augustus_run_tm_and_tmr", "threads")
    resources:
        mem_gb=snk_mem_gb("augustus_run_tm_and_tmr"),
        time_h=snk_time_h("augustus_run_tm_and_tmr"),
        job_id=lambda wildcards, attempt: f"augustus-parallel-tmr-{wildcards.genome}-{attempt}"
    log:
        f"{config['work_dir']}/logs/augustus_run/{{genome}}.log"
    run:
        run_augustus_parallel(
            input=input, output=output, params=params, wildcards=wildcards,
            log_path=log[0],
            genome_work_dir=f"{params.work_dir}/augustus_parallel_temp_{wildcards.genome}",
            with_tmr=True,
            threads=threads,
        )

rule augustus_run_tm_only:
    """
    Launches the parallel augustus_parallel.py pipeline for genomes without RNA-seq,
    generating only the augTM output using chromosome-based parallelization.
    """
    input:
        script="cat/augustus_parallel.py",
        fasta=f"{config['work_dir']}/genome_files/{{genome}}.fa",
        coding_gp=f"{config['work_dir']}/transMap/{{genome}}_coding.gp",
        filtered_tm_psl=f"{config['work_dir']}/transMap/{{genome}}_filtered.psl",
        ref_psl=f"{config['work_dir']}/reference/{config['ref_genome']}.psl",
        annotation_gp=f"{config['work_dir']}/reference/{config['ref_genome']}.gp"
    output:
        tm_gtf=f"{config['work_dir']}/augustus/{{genome}}_augTM.gtf",
        tm_gtf_done=f"{config['work_dir']}/augustus/{{genome}}_augTM.gtf.done"
    wildcard_constraints:
        # Only run for genomes that do NOT have RNA-seq data AND when augustus is enabled
        genome = AUGUSTUS_NON_RNASEQ_GENOME_WC
    params:
        work_dir=config['work_dir'],
        species=config['augustus_species'],
        tm_cfg=config['tm_cfg_path'],
        utr=1 if config.get('predict_utr') else 0
    log:
        f"{config['work_dir']}/logs/augustus_run/{{genome}}.log"
    threads: 1 if IS_CLUSTER else get_local_res("augustus_run_tm_only", "threads")
    resources:
        mem_gb=snk_mem_gb("augustus_run_tm_only"),
        time_h=snk_time_h("augustus_run_tm_only"),
        job_id=lambda wildcards, attempt: f"augustus-parallel-tm-{wildcards.genome}-{attempt}"
    run:
        run_augustus_parallel(
            input=input, output=output, params=params, wildcards=wildcards,
            log_path=log[0],
            genome_work_dir=f"{params.work_dir}/augustus_parallel_temp_{wildcards.genome}",
            with_tmr=False,
            threads=threads,
        )

rule augustus_convert_tm_gtf_to_gp:
    """
    Post-processing step to convert Augustus TM GTF files to GenePred.
    Runs for each genome with Augustus TM output.
    """
    input:
        gtf=f"{config['work_dir']}/augustus/{{genome}}_augTM.gtf",
        gtf_done=f"{config['work_dir']}/augustus/{{genome}}_augTM.gtf.done"
    output:
        gp=f"{config['work_dir']}/augustus/{{genome}}_augTM.gp"
    wildcard_constraints:
        # Only run for genomes that have Augustus enabled
        genome = AUGUSTUS_GENOME_WC
    resources:
        mem_gb=snk_mem_gb("augustus_convert_tm_gtf_to_gp"),

        time_h=2,
        job_id=lambda wildcards, attempt: f"aug-convert-tm-{wildcards.genome}-{attempt}"
    log:
        f"{config['work_dir']}/logs/augustus_convert/{{genome}}_augTM.log"
    shell:
        """
        if [ -s {input.gtf} ]; then
            gtfToGenePred -genePredExt {input.gtf} {output.gp} &> {log}
        else
            echo "Empty Augustus TM GTF - creating empty GenePred" > {log}
            touch {output.gp}
        fi
        """

rule augustus_convert_tmr_gtf_to_gp:
    """
    Post-processing step to convert Augustus TMR GTF files to GenePred.
    Only runs for genomes with RNA-seq data (rnaseq_genomes).
    """
    input:
        gtf=f"{config['work_dir']}/augustus/{{genome}}_augTMR.gtf",
        gtf_done=f"{config['work_dir']}/augustus/{{genome}}_augTMR.gtf.done"
    output:
        gp=f"{config['work_dir']}/augustus/{{genome}}_augTMR.gp"
    wildcard_constraints:
        # Only run for genomes that have RNA-seq data
        genome = RNASEQ_GENOME_WC
    resources:
        mem_gb=snk_mem_gb("augustus_convert_tmr_gtf_to_gp"),

        time_h=2,
        job_id=lambda wildcards, attempt: f"aug-convert-tmr-{wildcards.genome}-{attempt}"
    log:
        f"{config['work_dir']}/logs/augustus_convert/{{genome}}_augTMR.log"
    shell:
        """
        if [ -s {input.gtf} ]; then
            gtfToGenePred -genePredExt {input.gtf} {output.gp} &> {log}
        else
            echo "Empty Augustus TMR GTF - creating empty GenePred" > {log}
            touch {output.gp}
        fi
        """

# ═══════════════════════════════════════════════════════════════════════════════
# AUGUSTUS PAIRWISE MODE: Uses transMap_pairwise instead of transMap
# ═══════════════════════════════════════════════════════════════════════════════

rule augustus_extract_coding_gp_pairwise:
    """
    Extracts only coding transcripts from the filtered transMap_pairwise genePred.
    This is a pre-processing step for the main Augustus pipeline using pairwise chains.
    """
    input:
        filtered_gp=f"{config['work_dir']}/transMap_pairwise/{{genome}}_filtered.gp"
    output:
        coding_gp=f"{config['work_dir']}/transMap_pairwise/{{genome}}_coding.gp"
    wildcard_constraints:
        genome = AUGUSTUS_GENOME_WC
    resources:
        mem_gb=snk_mem_gb("augustus_extract_coding_gp_pairwise"),

        time_h=1,
        job_id=lambda wildcards, attempt: f"extract-coding-pairwise-{wildcards.genome}-{attempt}"
    shell:
        # A transcript is coding if the CDS start (col 6) != CDS end (col 7)
        "awk '$6 != $7' {input} > {output}"

rule augustus_run_tm_pairwise_and_tmr_pairwise:
    """
    Launches the parallel augustus_parallel.py pipeline for genomes with RNA-seq,
    generating both augTM_pairwise and augTMR_pairwise outputs using chromosome-based parallelization.
    Uses transMap_pairwise instead of transMap.
    """
    input:
        script="cat/augustus_parallel.py",
        fasta=f"{config['work_dir']}/genome_files/{{genome}}.fa",
        coding_gp=f"{config['work_dir']}/transMap_pairwise/{{genome}}_coding.gp",
        filtered_tm_psl=f"{config['work_dir']}/transMap_pairwise/{{genome}}_filtered.psl",
        ref_psl=f"{config['work_dir']}/reference/{config['ref_genome']}.psl",
        annotation_gp=f"{config['work_dir']}/reference/{config['ref_genome']}.gp",
        hints_db=f"{config['work_dir']}/hints_database/hints.db"
    output:
        tm_gtf=f"{config['work_dir']}/augustus/{{genome}}_augTM_pairwise.gtf",
        tmr_gtf=f"{config['work_dir']}/augustus/{{genome}}_augTMR_pairwise.gtf",
        tmr_gtf_done=f"{config['work_dir']}/augustus/{{genome}}_augTMR_pairwise.gtf.done",
        tm_gtf_done=f"{config['work_dir']}/augustus/{{genome}}_augTM_pairwise.gtf.done"
    wildcard_constraints:
        # Only run for genomes that have RNA-seq data AND when augustus is enabled
        genome = AUGUSTUS_RNASEQ_GENOME_WC
    params:
        work_dir=config['work_dir'],
        species=config['augustus_species'],
        tm_cfg=config['tm_cfg_path'],
        tmr_cfg=config['tmr_cfg_path'],
        utr=1 if config.get('predict_utr') else 0
    threads: 1 if IS_CLUSTER else get_local_res("augustus_run_tm_pairwise_and_tmr_pairwise", "threads")
    resources:
        mem_gb=snk_mem_gb("augustus_run_tm_pairwise_and_tmr_pairwise"),
        time_h=snk_time_h("augustus_run_tm_pairwise_and_tmr_pairwise"),
        job_id=lambda wildcards, attempt: f"augustus-parallel-tmr-pairwise-{wildcards.genome}-{attempt}"
    log:
        f"{config['work_dir']}/logs/augustus_run/{{genome}}_pairwise.log"
    run:
        run_augustus_parallel(
            input=input, output=output, params=params, wildcards=wildcards,
            log_path=log[0],
            genome_work_dir=f"{params.work_dir}/augustus_parallel_temp_{wildcards.genome}_pairwise",
            with_tmr=True,
            threads=threads,
        )

rule augustus_run_tm_pairwise_only:
    """
    Launches the parallel augustus_parallel.py pipeline for genomes without RNA-seq,
    generating only the augTM_pairwise output using chromosome-based parallelization.
    Uses transMap_pairwise instead of transMap.
    """
    input:
        script="cat/augustus_parallel.py",
        fasta=f"{config['work_dir']}/genome_files/{{genome}}.fa",
        coding_gp=f"{config['work_dir']}/transMap_pairwise/{{genome}}_coding.gp",
        filtered_tm_psl=f"{config['work_dir']}/transMap_pairwise/{{genome}}_filtered.psl",
        ref_psl=f"{config['work_dir']}/reference/{config['ref_genome']}.psl",
        annotation_gp=f"{config['work_dir']}/reference/{config['ref_genome']}.gp"
    output:
        tm_gtf=f"{config['work_dir']}/augustus/{{genome}}_augTM_pairwise.gtf",
        tm_gtf_done=f"{config['work_dir']}/augustus/{{genome}}_augTM_pairwise.gtf.done"
    wildcard_constraints:
        # Only run for genomes that do NOT have RNA-seq data AND when augustus is enabled
        genome = AUGUSTUS_NON_RNASEQ_GENOME_WC
    params:
        work_dir=config['work_dir'],
        species=config['augustus_species'],
        tm_cfg=config['tm_cfg_path'],
        utr=1 if config.get('predict_utr') else 0
    log:
        f"{config['work_dir']}/logs/augustus_run/{{genome}}_pairwise.log"
    threads: 1 if IS_CLUSTER else get_local_res("augustus_run_tm_pairwise_only", "threads")
    resources:
        mem_gb=snk_mem_gb("augustus_run_tm_pairwise_only"),
        time_h=snk_time_h("augustus_run_tm_pairwise_only"),
        job_id=lambda wildcards, attempt: f"augustus-parallel-tm-pairwise-{wildcards.genome}-{attempt}"
    run:
        run_augustus_parallel(
            input=input, output=output, params=params, wildcards=wildcards,
            log_path=log[0],
            genome_work_dir=f"{params.work_dir}/augustus_parallel_temp_{wildcards.genome}_pairwise",
            with_tmr=False,
            threads=threads,
        )

rule augustus_convert_tm_pairwise_gtf_to_gp:
    """
    Post-processing step to convert Augustus TM_pairwise GTF files to GenePred.
    Runs for each genome with Augustus TM_pairwise output.
    """
    input:
        gtf=f"{config['work_dir']}/augustus/{{genome}}_augTM_pairwise.gtf",
        gtf_done=f"{config['work_dir']}/augustus/{{genome}}_augTM_pairwise.gtf.done"
    output:
        gp=f"{config['work_dir']}/augustus/{{genome}}_augTM_pairwise.gp"
    wildcard_constraints:
        # Only run for genomes that have Augustus enabled
        genome = AUGUSTUS_GENOME_WC
    resources:
        mem_gb=snk_mem_gb("augustus_convert_tm_pairwise_gtf_to_gp"),

        time_h=2,
        job_id=lambda wildcards, attempt: f"aug-convert-tm-pairwise-{wildcards.genome}-{attempt}"
    log:
        f"{config['work_dir']}/logs/augustus_convert/{{genome}}_augTM_pairwise.log"
    shell:
        """
        if [ -s {input.gtf} ]; then
            gtfToGenePred -genePredExt {input.gtf} {output.gp} &> {log}
        else
            echo "Empty Augustus TM_pairwise GTF - creating empty GenePred" > {log}
            touch {output.gp}
        fi
        """

rule augustus_convert_tmr_pairwise_gtf_to_gp:
    """
    Post-processing step to convert Augustus TMR_pairwise GTF files to GenePred.
    Only runs for genomes with RNA-seq data (rnaseq_genomes).
    """
    input:
        gtf=f"{config['work_dir']}/augustus/{{genome}}_augTMR_pairwise.gtf",
        gtf_done=f"{config['work_dir']}/augustus/{{genome}}_augTMR_pairwise.gtf.done"
    output:
        gp=f"{config['work_dir']}/augustus/{{genome}}_augTMR_pairwise.gp"
    wildcard_constraints:
        # Only run for genomes that have RNA-seq data
        genome = RNASEQ_GENOME_WC
    resources:
        mem_gb=snk_mem_gb("augustus_convert_tmr_pairwise_gtf_to_gp"),

        time_h=2,
        job_id=lambda wildcards, attempt: f"aug-convert-tmr-pairwise-{wildcards.genome}-{attempt}"
    log:
        f"{config['work_dir']}/logs/augustus_convert/{{genome}}_augTMR_pairwise.log"
    shell:
        """
        if [ -s {input.gtf} ]; then
            gtfToGenePred -genePredExt {input.gtf} {output.gp} &> {log}
        else
            echo "Empty Augustus TMR_pairwise GTF - creating empty GenePred" > {log}
            touch {output.gp}
        fi
        """

# ═══════════════════════════════════════════════════════════════════════════════
# AUGUSTUS MP MODE: Uses miniprot predictions as templates to recover missing genes
# ═══════════════════════════════════════════════════════════════════════════════

rule miniprot_paf_to_genepred:
    """
    Convert miniprot PAF output to GenePred + real protein-space PSL.

    Each PAF row becomes one record. Multi-exon CIGAR (cg:Z:) is parsed
    into proper exon boundaries; paralogs keep distinct ``_2``, ``_3``, ...
    copy suffixes. The PSL holds real miniprot-derived alignment statistics
    that downstream rules turn into truthful AlnCoverage / AlnIdentity for
    augMP transcripts (no more fake 100/100 metrics).

    Filtering knobs are exposed under ``config['miniprot']`` but default to
    "off" so every alignment carries its real metrics into consensus, where
    they can be filtered honestly alongside transMap / txTM hits:
        min_coverage  default 0.0   (no filter)
        min_identity  default 0.0   (no filter)
        min_mapq      default 0     (no filter)
        min_score     default 0     (no filter)
    """
    input:
        paf=f"{config['work_dir']}/miniprot/{{genome}}_miniprot.paf"
    output:
        gp=f"{config['work_dir']}/miniprot/{{genome}}_miniprot.gp",
        psl=f"{config['work_dir']}/miniprot/{{genome}}_miniprot.psl"
    wildcard_constraints:
        genome = AUGMP_GENOME_WC
    log:
        f"{config['work_dir']}/logs/miniprot_to_gp/{{genome}}.log"
    resources:
        mem_gb=snk_mem_gb("miniprot_paf_to_genepred"),

        time_h=2,
        job_id=lambda wildcards, attempt: f"mp-to-gp-{wildcards.genome}-{attempt}"
    params:
        min_coverage=config.get('miniprot', {}).get('min_coverage', 0.0),
        min_identity=config.get('miniprot', {}).get('min_identity', 0.0),
        min_mapq=config.get('miniprot', {}).get('min_mapq', 0),
        min_score=config.get('miniprot', {}).get('min_score', 0),
    shell:
        """
        python -m cat.convert_miniprot_to_genepred {input.paf} {output.gp} \
            --psl {output.psl} \
            --min-coverage {params.min_coverage} \
            --min-identity {params.min_identity} \
            --min-mapq {params.min_mapq} \
            --min-score {params.min_score} \
            > {log} 2>&1
        """

rule miniprot_gp_to_hints:
    """Augustus miniprot2h hints (CDSpart + intron) from the converted genePred.

    Kept as a separate cheap rule so a hints glitch cannot delete the miniprot
    PAF, and so genomes that already have aln2hints output keep those files.
    """
    input:
        # Reconverting PAF must not rebuild Augustus; hints already exist.
        gp=ancient(f"{config['work_dir']}/miniprot/{{genome}}_miniprot.gp")
    output:
        hints=f"{config['work_dir']}/miniprot/{{genome}}_miniprot_hints.gff"
    wildcard_constraints:
        genome = AUGMP_GENOME_WC
    log:
        f"{config['work_dir']}/logs/miniprot_to_gp/{{genome}}_hints.log"
    resources:
        mem_gb=snk_mem_gb("miniprot_gp_to_hints"),
        time_h=2,
        job_id=lambda wildcards, attempt: f"mp-gp-hints-{wildcards.genome}-{attempt}"
    shell:
        """
        python -m cat.convert_miniprot_to_genepred \
            --from-gp {input.gp} --hints {output.hints} \
            > {log} 2>&1
        """

rule augustus_run_mp:
    """
    Augustus MP mode: Uses all miniprot transcripts as templates (like augTM uses TransMap).
    Runs Augustus on every miniprot prediction to refine gene structures.
    """
    input:
        script="cat/augustus_parallel.py",
        fasta=f"{config['work_dir']}/genome_files/{{genome}}.fa",
        coding_gp=f"{config['work_dir']}/miniprot/{{genome}}_miniprot.gp",
        filtered_tm_psl=f"{config['work_dir']}/transMap/{{genome}}_filtered.psl",
        ref_psl=f"{config['work_dir']}/reference/{config['ref_genome']}.psl",
        annotation_gp=f"{config['work_dir']}/reference/{config['ref_genome']}.gp",
        miniprot_hints=f"{config['work_dir']}/miniprot/{{genome}}_miniprot_hints.gff"
    output:
        mp_gtf=f"{config['work_dir']}/augustus/{{genome}}_augMP.gtf",
        mp_gtf_done=f"{config['work_dir']}/augustus/{{genome}}_augMP.gtf.done"
    wildcard_constraints:
        genome = AUGMP_GENOME_WC
    params:
        work_dir=config['work_dir'],
        species=config['augustus_species'],
        tm_cfg=config['tm_cfg_path'],
        utr=1 if config.get('predict_utr') else 0
    threads: 1 if IS_CLUSTER else get_local_res("augustus_run_mp", "threads")
    resources:
        mem_gb=snk_mem_gb("augustus_run_mp"),
        time_h=snk_time_h("augustus_run_mp"),
        job_id=lambda wildcards, attempt: f"augustus-mp-{wildcards.genome}-{attempt}"
    log:
        f"{config['work_dir']}/logs/augustus_mp/{{genome}}.log"
    run:
        import os
        import subprocess

        import shutil

        genome_work_dir = f"{params.work_dir}/augustus_mp_temp_{wildcards.genome}"
        os.makedirs(genome_work_dir, exist_ok=True)

        # On SUCCESS the (large) per-genome temp dir is removed to avoid leaking disk.
        # On FAILURE it is intentionally kept: the per-task SLURM .err/.out logs live
        # inside it and are the only way to diagnose why augMP produced nothing.
        mp_succeeded = False
        try:
            # Check if there are any miniprot-only transcripts
            with open(input.coding_gp) as f:
                num_transcripts = sum(1 for line in f if line.strip())

            shell(f"echo 'Genome: {wildcards.genome}' > {log[0]}")
            shell(f"echo 'Miniprot-only transcripts: {num_transcripts}' >> {log[0]}")

            if num_transcripts == 0:
                shell(f"touch {output.mp_gtf}")
                shell(f"echo 'No miniprot-only transcripts for {wildcards.genome}' > {output.mp_gtf_done}")
                shell(f"echo 'No miniprot-only transcripts - created empty output' >> {log[0]}")
                mp_succeeded = True
            else:
                shell(f"echo 'Running Augustus MP for {num_transcripts} miniprot-only transcripts' >> {log[0]}")

                cmd = [
                    "python", "-m", "cat.augustus_parallel",
                    "--genome_fasta", input.fasta,
                    "--coding_gp", input.coding_gp,
                    "--filtered_tm_psl", input.filtered_tm_psl,
                    "--ref_psl", input.ref_psl,
                    "--annotation_gp", input.annotation_gp,
                    "--tm_cfg", params.tm_cfg,
                    "--genome", wildcards.genome,
                    "--augustus_species", params.species,
                    "--utr", str(params.utr),
                    "--augustus_tm_gtf", output.mp_gtf,
                    "--miniprot_hints_gff", input.miniprot_hints,
                    "--work_dir", genome_work_dir,
                    "--num_cpus", str(max(1, int(threads))),
                ] + (["--no_slurm_preprocessing", "--no_slurm_transcripts", "--no_slurm_jobs",
                      "--execution_mode", "local"]
                     if not IS_CLUSTER else _aug_slurm_args("augustus_tm"))

                result = subprocess.run(cmd, capture_output=True, text=True)

                with open(log[0], 'a') as log_file:
                    log_file.write("\n=== COMMAND ===\n")
                    log_file.write(" ".join(cmd) + "\n\n")
                    log_file.write("=== STDOUT ===\n")
                    log_file.write(result.stdout + "\n\n")
                    log_file.write("=== STDERR ===\n")
                    log_file.write(result.stderr + "\n")

                if result.returncode != 0:
                    raise Exception(f"Augustus MP failed for {wildcards.genome}")

                with open(output.mp_gtf_done, 'w') as f:
                    f.write(f"Completed Augustus MP for {wildcards.genome}\n")
                    f.write(f"Processed {num_transcripts} miniprot-only transcripts\n")
            mp_succeeded = True
        finally:
            if mp_succeeded and os.path.isdir(genome_work_dir):
                # Best-effort cleanup: the outputs are already written, so a flaky
                # rmtree (common on NFS: lingering .nfs* handles or lag raising
                # "Directory not empty") must NEVER fail the rule and discard the
                # good augMP results. Retry a few times, then give up quietly.
                import time as _time
                cleaned = False
                last_err = None
                for _attempt in range(5):
                    try:
                        shutil.rmtree(genome_work_dir)
                        cleaned = True
                        break
                    except OSError as _e:
                        last_err = _e
                        _time.sleep(3)
                if not cleaned:
                    shutil.rmtree(genome_work_dir, ignore_errors=True)
                with open(log[0], 'a') as log_file:
                    if cleaned:
                        log_file.write(f"\nCleaned up temp directory: {genome_work_dir}\n")
                    else:
                        log_file.write(
                            f"\nWARNING: could not fully remove temp directory "
                            f"{genome_work_dir} ({last_err}); left best-effort cleanup. "
                            f"augMP outputs are valid and complete.\n"
                        )
            elif os.path.isdir(genome_work_dir):
                with open(log[0], 'a') as log_file:
                    log_file.write(
                        f"\nAugustus MP FAILED — keeping temp directory for diagnosis: "
                        f"{genome_work_dir}\n"
                        f"Inspect per-task logs under "
                        f"{genome_work_dir}/slurm_transcript_temp_{wildcards.genome}/ "
                        f"(and augustus_parallel_temp/) for the batch failure reason.\n"
                    )

rule augustus_convert_mp_gtf_to_gp:
    """
    Convert Augustus MP GTF to GenePred for consensus building.
    """
    input:
        gtf=f"{config['work_dir']}/augustus/{{genome}}_augMP.gtf",
        gtf_done=f"{config['work_dir']}/augustus/{{genome}}_augMP.gtf.done"
    output:
        gp=f"{config['work_dir']}/augustus/{{genome}}_augMP.raw.gp"
    wildcard_constraints:
        genome = AUGMP_GENOME_WC
    log:
        f"{config['work_dir']}/logs/augustus_convert/{{genome}}_augMP.log"
    resources:
        mem_gb=snk_mem_gb("augustus_convert_mp_gtf_to_gp"),

        time_h=2,
        job_id=lambda wildcards, attempt: f"aug-convert-mp-{wildcards.genome}-{attempt}"
    shell:
        """
        if [ -s {input.gtf} ]; then
            gtfToGenePred -genePredExt {input.gtf} {output.gp} &> {log}
        else
            echo "Empty Augustus MP GTF - creating empty GenePred" > {log}
            touch {output.gp}
        fi
        """

rule fix_augmp_gene_names:
    """
    Fix augMP genePred files by replacing transcript IDs in name2 field with gene names.
    Uses reference database to map transcript IDs to gene names.
    """
    input:
        gp=f"{config['work_dir']}/augustus/{{genome}}_augMP.raw.gp",
        ref_db=f"{config['work_dir']}/databases/{config['ref_genome']}.db"
    output:
        done=touch(f"{config['work_dir']}/databases/{{genome}}_augMP_gene_names_fixed.done")
    wildcard_constraints:
        genome = AUGMP_GENOME_WC
    log:
        f"{config['work_dir']}/logs/fix_augmp_gene_names/{{genome}}.log"
    resources:
        mem_gb=snk_mem_gb("fix_augmp_gene_names"),
        time_h=snk_time_h("fix_augmp_gene_names"),
        job_id=lambda wildcards, attempt: f"fix-augmp-{wildcards.genome}-{attempt}"
    shell:
        """
        python -m cat.fix_augmp_gene_names \
            --ref-db {input.ref_db} \
            --augmp-files {input.gp} \
            >> {log} 2>&1 && touch {output.done}
        """

# ═══════════════════════════════════════════════════════════════════════════════

rule run_augustus_pb:
    input:
        script="cat/augustus_pb_parallel.py",
        fasta=f"{config['work_dir']}/genome_files/{{genome}}.fa",
        sizes=f"{config['work_dir']}/genome_files/{{genome}}.chrom.sizes",
        hints_gff=f"{config['work_dir']}/hints_database/{{genome}}_extrinsic_hints.gff"
    output:
        raw_gtf=f"{config['work_dir']}/augustus_pb/{{genome}}_raw_augPB.gtf",
        gtf=f"{config['work_dir']}/augustus_pb/{{genome}}_augPB.gtf",
        gp=f"{config['work_dir']}/augustus_pb/{{genome}}_augPB.gp"
    wildcard_constraints:
        genome = AUGUSTUS_PB_GENOME_WC
    params:
        work_dir=config['work_dir'],
        species=config['augustus_species'],
        pb_cfg=config.get('pb_cfg_path', ''),
        utr=1 if config.get('predict_utr') else 0,
        chunksize=config.get('pb_genome_chunksize', 11000000),
        overlap=config.get('pb_genome_overlap', 1000000)
    log:
        f"{config['work_dir']}/logs/augustus_pb/{{genome}}.log"
    threads: 1 if IS_CLUSTER else get_local_res("run_augustus_pb", "threads")
    resources:
        mem_gb=snk_mem_gb("run_augustus_pb"),
        time_h=snk_time_h("run_augustus_pb"),
        job_id=lambda wildcards, attempt: f"augustus-pb-parallel-{wildcards.genome}-{attempt}"
    run:
        # Create temporary work directory for this genome
        genome_work_dir = f"{params.work_dir}/augustus_pb_parallel_temp_{wildcards.genome}"
        os.makedirs(genome_work_dir, exist_ok=True)

        # Run the parallel Augustus PB pipeline
        cmd = [
            "python", "-m", "cat.augustus_pb_parallel",
            "--genome_fasta", input.fasta,
            "--chrom_sizes", input.sizes,
            "--hints_gff", input.hints_gff,
            "--pb_cfg", params.pb_cfg,
            "--raw_gtf", output.raw_gtf,
            "--gtf", output.gtf,
            "--gp", output.gp,
            "--species", params.species,
            "--utr", str(params.utr),
            "--chunksize", str(params.chunksize),
            "--overlap", str(params.overlap),
            "--work_dir", genome_work_dir,
            "--num_cpus", str(max(1, int(threads))),
        ] + (["--no_slurm_preprocessing", "--no_slurm_jobs", "--execution_mode", "local"]
             if not IS_CLUSTER else _aug_slurm_args("augustus_pb"))

        # try/finally so the per-genome temp dir is always cleaned up, even on
        # failure — otherwise failed/retried jobs leak (large) temp dirs.
        try:
            shell(_shell_join(cmd) + f" > {log} 2>&1")
        finally:
            if os.path.exists(genome_work_dir):
                shell(f"rm -rf {genome_work_dir}")

rule convert_stringtie_to_strg:
    """
    Convert StringTie GTF to a clean strg-prefixed GTF. This produces
    a standalone strg mode that feeds into the consensus pipeline.
    Only runs for genomes with isoseq data and stringtie enabled.
    """
    input:
        script="cat/convert_stringtie_to_augpb_format.py",
        temp_gtf=f"{config['work_dir']}/stringtie/{{genome}}_temp_stringtie.gtf"
    output:
        gtf=f"{config['work_dir']}/stringtie/{{genome}}_strg.gtf"
    wildcard_constraints:
        genome = STRG_GENOME_WC
    log:
        f"{config['work_dir']}/logs/stringtie_run/{{genome}}_strg_convert.log"
    threads: 1 if IS_CLUSTER else get_local_res("stringtie_convert", "threads")
    resources:
        mem_gb=snk_mem_gb("stringtie_convert"),
        time_h=snk_time_h("stringtie_convert"),
        job_id=lambda wildcards, attempt: f"strg-convert-{wildcards.genome}-{attempt}"
    run:
        work_dir = config['work_dir']
        genome = wildcards.genome
        job_script = f"{work_dir}/stringtie/{genome}_strg_convert_job.sh"

        script_content = build_sbatch_header(
            "stringtie_convert",
            f"strg-convert-{genome}",
            f"{work_dir}/logs/stringtie_run/{genome}_strg_convert_slurm.out",
            f"{work_dir}/logs/stringtie_run/{genome}_strg_convert_slurm.err",
        ) + f"""
python -m cat.convert_stringtie_to_augpb_format {input.temp_gtf} {output.gtf} >> {log[0]} 2>&1
"""

        with open(log[0], 'a') as log_file:
            log_file.write(f"Submitting StringTie->strg conversion job for {genome}...\n")
            run_or_submit(
                script_content,
                job_script,
                [output.gtf],
                log_file,
                "stringtie_convert",
                max_wait_s=timeout_s("stringtie_convert"),
            )

rule convert_strg_gtf_to_gp:
    """Convert the strg GTF to GenePred for consensus building."""
    input:
        gtf=f"{config['work_dir']}/stringtie/{{genome}}_strg.gtf"
    output:
        gp=f"{config['work_dir']}/stringtie/{{genome}}_strg.gp"
    wildcard_constraints:
        genome = STRG_GENOME_WC
    log:
        f"{config['work_dir']}/logs/stringtie_run/{{genome}}_strg_gp.log"
    threads: 1 if IS_CLUSTER else get_local_res("stringtie_gp", "threads")
    resources:
        mem_gb=snk_mem_gb("stringtie_gp"),
        time_h=snk_time_h("stringtie_gp"),
        job_id=lambda wildcards, attempt: f"strg-gp-{wildcards.genome}-{attempt}"
    run:
        work_dir = config['work_dir']
        genome = wildcards.genome
        job_script = f"{work_dir}/stringtie/{genome}_strg_gp_job.sh"

        script_content = build_sbatch_header(
            "stringtie_gp",
            f"strg-gp-{genome}",
            f"{work_dir}/logs/stringtie_run/{genome}_strg_gp_slurm.out",
            f"{work_dir}/logs/stringtie_run/{genome}_strg_gp_slurm.err",
        ) + f"""
if [ -s {input.gtf} ]; then
    gtfToGenePred -genePredExt {input.gtf} {output.gp} >> {log[0]} 2>&1
else
    touch {output.gp}
    echo "Empty input GTF, created empty GP" >> {log[0]}
fi
"""

        with open(log[0], 'a') as log_file:
            log_file.write(f"Submitting strg GTF->GP conversion job for {genome}...\n")
            run_or_submit(
                script_content,
                job_script,
                [output.gp],
                log_file,
                "stringtie_gp",
                max_wait_s=timeout_s("stringtie_gp"),
            )

def get_denovo_gp(wildcards):
    """Helper function to find the correct de novo genePred based on the mode."""
    gp_map = {
        "augPB": f"{config['work_dir']}/augustus_pb/{wildcards.genome}_augPB.gp",
        "strg": f"{config['work_dir']}/stringtie/{wildcards.genome}_strg.gp",
    }
    if wildcards.mode not in gp_map:
        raise ValueError(f"Invalid mode for parent gene assignment: {wildcards.mode}")
    return gp_map[wildcards.mode]

def get_denovo_parent_tablename(wildcards):
    """Returns the correct SQL table name based on the mode."""
    table_map = {
        "augPB": "AugPbAlternativeGenes",
        "strg": "StrgAlternativeGenes",
    }
    if wildcards.mode not in table_map:
        raise ValueError(f"Invalid mode for parent gene assignment: {wildcards.mode}")
    return table_map[wildcards.mode]

rule find_denovo_parents:
    """
    Assigns parental genes to de novo transcripts from AugustusPB or StringTie
    by comparing them to TransMap projections.
    """
    input:
        # Wait for init_target_genome_database: it (re)creates this DB file, and Snakemake
        # deletes a job's output before running it, so a write made earlier is lost.
        # ancient(): the DB is a shared mutable container; its mtime is not a rerun trigger.
        genome_db=ancient(f"{config['work_dir']}/databases/{{genome}}.db"),
        denovo_gp=get_denovo_gp,
        filtered_tm_gp=f"{config['work_dir']}/transMap/{{genome}}_filtered.gp",
        unfiltered_tm_gp=f"{config['work_dir']}/transMap/{{genome}}.gp",
        sizes=f"{config['work_dir']}/genome_files/{{genome}}.chrom.sizes",
    output:
        done_file=temp(f"{config['work_dir']}/databases/{{genome}}_{{mode}}_parents.done")
    params:
        script="cat.parent_gene_assignment_cluster" if IS_CLUSTER else "cat.parent_gene_assignment",
        db_path=f"{config['work_dir']}/databases/{{genome}}.db",
        table_name=get_denovo_parent_tablename,
        cluster_args=(
            f"--execution-mode {EXECUTION_MODE} "
            f"--partition \"{_slurm_partition('find_denovo_parents')}\" "
            f"--exclude-nodes \"{_slurm_exclude()}\" "
            f"--module-load \"{_slurm_module()}\" "
            f"--sge-parallel-env {config.get('cluster', {}).get('sge', {}).get('parallel_env', 'smp')} "
            f"--sge-memory-flag {config.get('cluster', {}).get('sge', {}).get('memory_flag', 'h_vmem')} "
            f"--memory {int(get_res('find_denovo_parents', 'mem').rstrip('G'))} "
            f"--cpus {get_res('find_denovo_parents', 'cpus')} "
            f"--time {get_res('find_denovo_parents', 'time')} "
            f"--max-jobs {get_res('find_denovo_parents', 'max_concurrent_jobs')} "
            f"--cleanup"
        ) if IS_CLUSTER else ""
    log:
        f"{config['work_dir']}/logs/find_denovo_parents/{{genome}}_{{mode}}.log"
    threads: 1 if IS_CLUSTER else get_local_res("find_denovo_parents", "threads")
    resources:
        mem_gb=snk_mem_gb("find_denovo_parents"),
        time_h=snk_time_h("find_denovo_parents"),
        job_id=lambda wildcards, attempt: f"parents-{wildcards.genome}-{wildcards.mode}-{attempt}"
    shell:
        """
        python -m {params.script} \
            --filtered-tm-gp {input.filtered_tm_gp} \
            --unfiltered-tm-gp {input.unfiltered_tm_gp} \
            --chrom-sizes {input.sizes} \
            --denovo-gp {input.denovo_gp} \
            --db-path {params.db_path} \
            --table-name {params.table_name} \
            {params.cluster_args} > {log} 2>&1 && \
        touch {output.done_file}
        """

rule isoseq_construct_structures:
    input:
        # Depends on the per-genome hints file from the generate_extrinsic_hints rule
        hints_gff=f"{config['work_dir']}/hints_database/{{genome}}_extrinsic_hints.gff"
    output:
        done_file=touch(f"{config['work_dir']}/databases/{{genome}}_isoseq_structures.done")
    params:
        db_path=f"{config['work_dir']}/databases/{{genome}}.db"
    log:
        f"{config['work_dir']}/logs/isoseq_structures/{{genome}}.log"
    script:
        "cat/isoseq_transcripts_wrapper.py"

def get_active_modes_for_wildcards(wildcards):
    genome = wildcards.genome
    if genome in ANCESTOR_GENOMES:
        modes = [m for m in ANCESTOR_MODES if m in VALID_ANCESTOR_MODES]
        if not rcfg("consensus_miniprot", True):
            modes = [m for m in modes if m != "miniprot"]
        return modes

    modes = ['transMap']
    if TRANSMAP_PAIRWISE:
        modes.append('transMap_pairwise')

    # Add modes based on the main config flags
    if config.get("txTM", False):
        modes.append('txTM')
    if LIFTOFF:
        modes.append('liftoff')
    if config.get("augustus", False):
        modes.append('augTM')
        if TRANSMAP_PAIRWISE:
            modes.append('augTM_pairwise')
        if genome in config.get("rnaseq_genomes", []):
            modes.append('augTMR')
            if TRANSMAP_PAIRWISE:
                modes.append('augTMR_pairwise')
        modes.append('augMP')
        if rcfg("consensus_miniprot", True) and genome in AUGMP_GENOMES:
            modes.append('miniprot')
    if config.get("augustus_pb", False) and genome in config.get("isoseq_genomes", []):
        modes.append('augPB')
    if config.get("stringtie", False) and genome in config.get("isoseq_genomes", []) and genome in config.get("stringtie_genomes", TARGET_GENOMES):
        modes.append('strg')
        
    return modes


def get_alignment_modes_for_genome(wildcards):
    """Per-genome alignment modes that require align_transcripts/evaluate_transcripts."""
    return [m for m in get_active_modes_for_wildcards(wildcards) if m in ALL_ALIGNMENT_MODES]


def get_align_transcript_outputs(wildcards):
    """Determines the expected output PSL files for the align_transcripts rule."""
    work_dir = config["work_dir"]
    output_dir=f"{work_dir}/transcript_alignment"
    active_modes = get_alignment_modes_for_genome(wildcards)
    
    psl_files = []
    for mode in active_modes:
        psl_files.append(f"{output_dir}/{wildcards.genome}_{mode}_mRNA.psl")
        psl_files.append(f"{output_dir}/{wildcards.genome}_{mode}_CDS.psl")
        
    return psl_files

def get_gps_for_alignment(wildcards):
    """Helper to get all GP paths for a genome's active modes."""
    # This dictionary provides a clear mapping from mode to file path
    gp_path_map = mode_gp_paths(wildcards.genome)
    return [gp_path_map[mode] for mode in get_active_modes_for_wildcards(wildcards)]

def get_gp_path_for_mode(wildcards):
    """Helper to get the genePred path for a single, specific transcript mode."""
    return mode_gp_paths(wildcards.genome)[wildcards.alignment_mode]


rule align_transcripts:
    input:
        script="cat/align_transcripts.py",
        ref_db=f"{config['work_dir']}/databases/{config['ref_genome']}.db",
        ref_gp=f"{config['work_dir']}/reference/{config['ref_genome']}.gp",
        ref_fasta=f"{config['work_dir']}/genome_files/{config['ref_genome']}.fa",
        genome_fasta=f"{config['work_dir']}/genome_files/{{genome}}.fa",
        # Get the specific genePred for this single mode
        gp=get_gp_path_for_mode,
        setup_done=rules.setup_pipeline_directories.output.setup_done,
        # Ensure augMP gene names are fixed before alignment when using augMP mode
        augmp_fix=lambda w: f"{config['work_dir']}/databases/{w.genome}_augMP_gene_names_fixed.done" if w.alignment_mode == 'augMP' else config['work_dir'] + "/.setup_done"
    output:
        mrna_psl=f"{config['work_dir']}/transcript_alignment/{{genome}}_{{alignment_mode}}_mRNA.psl",
        cds_psl=f"{config['work_dir']}/transcript_alignment/{{genome}}_{{alignment_mode}}_CDS.psl"
    wildcard_constraints:
        # Only include modes that are actually enabled in the config
        genome=ANNOTATION_GENOME_WC,
        alignment_mode=f"({'|'.join(ALL_ALIGNMENT_MODES)})"
    params:
        mode_file_args=lambda w, input, output: (
            f"--mode-files {w.alignment_mode} {input.gp} {output.mrna_psl} {output.cds_psl}"
        ),
        job_store=f"file:{config['work_dir']}/toil_job_stores/align_transcripts_{{genome}}_{{alignment_mode}}",
        job_store_dir=f"{config['work_dir']}/toil_job_stores/align_transcripts_{{genome}}_{{alignment_mode}}",
        work_dir=config['work_dir'],
        genome_name=f"{{genome}}",
        use_cluster=IS_CLUSTER,
        execution_mode=EXECUTION_MODE,
        exclude_nodes=_slurm_exclude(),
        module_load=_slurm_module(),
        sge_parallel_env=config.get('cluster', {}).get('sge', {}).get('parallel_env', 'smp'),
        sge_memory_flag=config.get('cluster', {}).get('sge', {}).get('memory_flag', 'h_vmem'),
        memory=int(get_res("align_transcripts", "mem").rstrip("G")),
        cpus=get_res("align_transcripts", "cpus"),
        walltime=get_res("align_transcripts", "time"),
        partition=_slurm_partition("align_transcripts"),
        max_jobs=get_res("align_transcripts", "max_concurrent_jobs"),
        timeout_hours=get_res("align_transcripts", "timeout_hours"),
        chunk_size=get_res("align_transcripts", "chunk_size"),
        max_ref_span=rcfg("tm_max_ref_span", 5),
    log:
        f"{config['work_dir']}/logs/align_transcripts/{{genome}}_{{alignment_mode}}.log"
    threads: 1 if IS_CLUSTER else get_local_res("align_transcripts", "threads")
    resources:
        mem_gb=snk_mem_gb("align_transcripts"),
        time_h=snk_time_h("align_transcripts"),
        job_id=lambda wildcards, attempt: f"align-{wildcards.genome}-{wildcards.alignment_mode}-{attempt}"
    shell:
        r"""
        if [ "{params.use_cluster}" = "True" ]; then
            echo "Using {params.execution_mode}-based transcript alignment for {wildcards.genome} {wildcards.alignment_mode}" > {log}
            # Invoke as a module so Toil can load jobs from the `cat` package
            # (python cat/align_transcripts.py fails: "loading a user script from a package directory").
            python -m cat.align_transcripts \
              --mode cluster \
              --execution-mode {params.execution_mode} \
              --genome {params.genome_name} \
              --ref-genome-fasta {input.ref_fasta} \
              --genome-fasta {input.genome_fasta} \
              --annotation-gp {input.ref_gp} \
              --ref-db-path {input.ref_db} \
              {params.mode_file_args} \
              --partition "{params.partition}" \
              --exclude-nodes "{params.exclude_nodes}" \
              --module-load "{params.module_load}" \
              --sge-parallel-env {params.sge_parallel_env} \
              --sge-memory-flag {params.sge_memory_flag} \
              --memory {params.memory} \
              --cpus {params.cpus} \
              --time {params.walltime} \
              --max-jobs {params.max_jobs} \
              --timeout-hours {params.timeout_hours} \
              --chunk-size {params.chunk_size} \
              --max-ref-span {params.max_ref_span} \
              --cleanup >> {log} 2>&1
        else
            echo "Using local transcript alignment for {wildcards.genome} {wildcards.alignment_mode}" > {log}
            mkdir -p "$(dirname {params.job_store_dir})"
            rm -rf {params.job_store_dir}
            # Short workDir avoids Toil path-length issues on deep shared filesystems.
            TOIL_WORKDIR="${{TMPDIR:-/tmp}}"
            mkdir -p "$TOIL_WORKDIR"
            python -m cat.align_transcripts \
              --mode toil \
              {params.job_store} \
              --workDir "$TOIL_WORKDIR" \
              --batchSystem single_machine \
              --maxCores {threads} \
              --logFile {log} \
              --ref-genome-fasta {input.ref_fasta} \
              --genome-fasta {input.genome_fasta} \
              --annotation-gp {input.ref_gp} \
              --ref-db-path {input.ref_db} \
              --genome {params.genome_name} \
              --max-ref-span {params.max_ref_span} \
              {params.mode_file_args} >> {log} 2>&1
        fi
        """

rule evaluate_transcripts:
    """
    Evaluates transcript predictions for each mode (transMap, augTM, etc.)
    by comparing alignments to the reference annotation. This rule runs
    once per-genome, per-mode.
    """
    input:
        ref_gp=f"{config['work_dir']}/reference/{config['ref_genome']}.gp",
        target_fasta=f"{config['work_dir']}/genome_files/{{genome}}.fa",
        gp=get_gp_path_for_mode,
        mrna_psl=f"{config['work_dir']}/transcript_alignment/{{genome}}_{{alignment_mode}}_mRNA.psl",
        cds_psl=f"{config['work_dir']}/transcript_alignment/{{genome}}_{{alignment_mode}}_CDS.psl",
        # Shared mutable DB container: require it to exist, but do not use mtime
        # as a rerun trigger (many rules write into it).
        db_path=ancient(f"{config['work_dir']}/databases/{{genome}}.db"),
    output:
        # Create a done file for each mode to signal completion
        done_file=f"{config['work_dir']}/databases/{{genome}}_{{alignment_mode}}_evaluation.done",
        resolved_df=f"{config['work_dir']}/databases/{{genome}}_{{alignment_mode}}_resolved_df.pkl"
    wildcard_constraints:
        genome=ANNOTATION_GENOME_WC,
        alignment_mode=f"({'|'.join(ALL_ALIGNMENT_MODES)})"
    params:
        script="cat.classify_cluster" if IS_CLUSTER else "cat.classify",
        ref_db_path=f"{config['work_dir']}/databases/{config['ref_genome']}.db",
        mode_file_args=lambda w, input: f"{w.alignment_mode} {input.gp} {input.mrna_psl} {input.cds_psl}",
        cluster_args=(
            f"--execution-mode {EXECUTION_MODE} "
            f"--partition \"{_slurm_partition('evaluate_transcripts')}\" "
            f"--exclude-nodes \"{_slurm_exclude()}\" "
            f"--module-load \"{_slurm_module()}\" "
            f"--sge-parallel-env {config.get('cluster', {}).get('sge', {}).get('parallel_env', 'smp')} "
            f"--sge-memory-flag {config.get('cluster', {}).get('sge', {}).get('memory_flag', 'h_vmem')} "
            f"--memory {int(get_res('evaluate_transcripts', 'mem').rstrip('G'))} "
            f"--cpus {get_res('evaluate_transcripts', 'cpus')} "
            f"--time {get_res('evaluate_transcripts', 'time')} "
            f"--max-jobs {get_res('evaluate_transcripts', 'max_concurrent_jobs')} "
            f"--chunk-size {get_res('evaluate_transcripts', 'chunk_size')} "
            f"--cleanup"
        ) if IS_CLUSTER else ""
    log:
        f"{config['work_dir']}/logs/evaluate_transcripts/{{genome}}_{{alignment_mode}}.log"
    threads: 1 if IS_CLUSTER else get_local_res("evaluate_transcripts", "threads")
    resources:
        mem_gb=snk_mem_gb("evaluate_transcripts"),
        time_h=snk_time_h("evaluate_transcripts"),
        job_id=lambda wildcards, attempt: f"eval-{wildcards.genome}-{wildcards.alignment_mode}-{attempt}"
    shell:
        """
        (
        python -m {params.script} \\
            --annotation-gp {input.ref_gp} \\
            --ref-db-path {params.ref_db_path} \\
            --fasta {input.target_fasta} \\
            --db-path {input.db_path} \\
            --resolved-df {output.resolved_df} \\
            --mode-files {params.mode_file_args} \\
            {params.cluster_args}

        python3 - <<PY
import pandas as pd
import os
from tools.sqlite import write_dataframes
genome_db = "{input.db_path}"
pickle_file = "{output.resolved_df}"

if not os.path.exists(pickle_file):
    print(f"Error: Pickle file {{pickle_file}} does not exist")
    exit(1)

try:
    results = pd.read_pickle(pickle_file)
    # Flock + one exclusive transaction for all tables from this mode. pandas
    # to_sql commits per table and would otherwise release the lock mid-replace
    # when concurrent evaluate jobs hit the same genome DB.
    write_dataframes(genome_db, results)
except Exception as e:
    print(f"Error processing pickle file {{pickle_file}}: {{e}}")
    exit(1)
PY
        touch {output.done_file}
        ) > {log} 2>&1
        """

def get_evaluation_done_inputs(wildcards):
    """
    Collect only the evaluation.done files for the supported alignment modes.
    Uses per-genome active modes so e.g. augTMR is not required for genomes
    without RNA-seq (bosTau8), while ancestors only get ancestor_modes
    (transMap / transMap_pairwise / txTM / augMP).
    """
    alignment_modes = get_alignment_modes_for_genome(wildcards)
    return expand(
        f"{config['work_dir']}/databases/{{genome}}_{{alignment_mode}}_evaluation.done",
        work_dir=config["work_dir"],
        genome=wildcards.genome,
        alignment_mode=alignment_modes
    )

rule aggregate_evaluations:
    input:
        get_evaluation_done_inputs
    output:
        # This is the exact file that the generate_consensus rule is missing
        touch(f"{config['work_dir']}/logs/{{genome}}_evaluation.done")
    wildcard_constraints:
        genome=ANNOTATION_GENOME_WC,
    resources:
        mem_gb=snk_mem_gb("aggregate_evaluations"),

        time_h=1,
        job_id=lambda wildcards, attempt: f"agg-eval-{wildcards.genome}-{attempt}"
    shell:
        # The presence of the input files is enough, we just need to create the
        # output file to resolve the dependency for the next step.
        "echo 'All evaluation modes for {wildcards.genome} are complete.'"


def get_consensus_inputs(wildcards):
    """Dynamically determines all input files required for consensus generation."""
    work_dir = config["work_dir"]
    genome = wildcards.genome
    active_modes = get_active_modes_for_wildcards(wildcards) # Use the single source of truth

    # Base inputs that are always required
    inputs = {
        # ancient(): the per-genome DB is a shared mutable container; consensus
        # freshness is signalled by the explicit .done markers below (tm_eval_done,
        # parent_done, psl_metrics_done), so the DB's bumped mtime must not force a
        # spurious consensus rerun.
        'db_path': ancient(f"{work_dir}/databases/{genome}.db"),
        'ref_db_path': f"{work_dir}/databases/{config['ref_genome']}.db",
        'fasta': f"{work_dir}/genome_files/{genome}.fa",
        'ref_gp': f"{work_dir}/reference/{config['ref_genome']}.gp",
        'tm_eval_done': f"{work_dir}/databases/{genome}.tm_eval.done",
        'eval_done': f"{work_dir}/logs/{genome}_evaluation.done",
    }
    # Pairwise map + filter (only when the pairwise path is enabled). Consensus
    # uses the *unfiltered* pairwise GP (filter --filter-overlapping-genes drops
    # many ref PC genes e.g. at collapsed loci).
    if TRANSMAP_PAIRWISE and "transMap_pairwise" in active_modes:
        inputs['transmap_pairwise_gp'] = f"{work_dir}/transMap_pairwise/{genome}_span_capped.gp"
        inputs['transmap_pairwise_filtered'] = f"{work_dir}/transMap_pairwise/{genome}_filtered.gp"

    # Map each mode to its specific genePred file path
    gp_path_map = mode_gp_paths(genome, work_dir)
    # Consensus reads unfiltered pairwise after the 5× reference-span cap.
    if TRANSMAP_PAIRWISE:
        gp_path_map['transMap_pairwise'] = f"{work_dir}/transMap_pairwise/{genome}_span_capped.gp"
    gp_list = [gp_path_map[mode] for mode in active_modes]
    inputs['gp_list'] = gp_list

    parent_modes = {'augPB', 'strg'}
    inputs['parent_done'] = [f"{work_dir}/databases/{genome}_{mode}_parents.done"
                             for mode in active_modes if mode in parent_modes]
    
    # augMP requires fix_augmp_gene_names to run before consensus uses the GP file
    inputs['augmp_fix_done'] = [f"{work_dir}/databases/{genome}_augMP_gene_names_fixed.done"] if 'augMP' in active_modes else [f"{work_dir}/.setup_done"]
    
    # BAM files for computing real RNA-seq support
    genome_data = config.get("transcriptomic_data", {}).get(genome, {})
    bam_files = genome_data.get("bam", []) + genome_data.get("intronbam", [])
    isoseq_bam_files = genome_data.get("isoseq_bam", [])
    if bam_files:
        inputs['rnaseq_bams'] = bam_files
    if isoseq_bam_files:
        inputs['isoseq_bams'] = isoseq_bam_files

    # Ensure PSL-derived metrics are present for consensus (improves fragment filtering
    # and makes behavior closer to (or better than) txTM across modes).
    work_dir = config["work_dir"]
    genome = wildcards.genome
    done_files = []
    if "txTM" in active_modes:
        done_files.append(f"{work_dir}/databases/{genome}_txTM_psl_metrics.done")
    if "transMap" in active_modes:
        done_files.append(f"{work_dir}/databases/{genome}_transMap_psl_metrics.done")
    if "transMap_pairwise" in active_modes:
        done_files.append(f"{work_dir}/databases/{genome}_transMap_pairwise_psl_metrics.done")
    # augMP has no native DB metrics tables; add the real miniprot-PSL-derived
    # coverage/identity (see generate_augMP_psl) so consensus filtering treats
    # augMP like other modes. Applies to both leaves and ancestors.
    if "augMP" in active_modes:
        done_files.append(f"{work_dir}/databases/{genome}_augMP_psl_metrics.done")
    if "miniprot" in active_modes:
        done_files.append(f"{work_dir}/databases/{genome}_miniprot_psl_metrics.done")
    inputs["psl_metrics_done"] = done_files
    
    return inputs


def psl_metrics_prior_after_txTM(wildcards):
    """Order PSL metric DB writes: transMap runs after txTM (or setup) to avoid sqlite lock errors."""
    if wildcards.genome in ANCESTOR_GENOMES:
        if "txTM" in ANCESTOR_MODES:
            return f"{config['work_dir']}/databases/{wildcards.genome}_txTM_psl_metrics.done"
        return f"{config['work_dir']}/.setup_done"
    if config.get("txTM", False):
        return f"{config['work_dir']}/databases/{wildcards.genome}_txTM_psl_metrics.done"
    return f"{config['work_dir']}/.setup_done"


def psl_metrics_prior_for_augMP(wildcards):
    """Order PSL metric DB writes: augMP runs after the last map-mode metrics write."""
    genome = wildcards.genome
    modes = (ANCESTOR_MODES if genome in ANCESTOR_GENOMES
             else get_active_modes_for_wildcards(wildcards))
    if "transMap_pairwise" in modes:
        return f"{config['work_dir']}/databases/{genome}_transMap_pairwise_psl_metrics.done"
    if "transMap" in modes:
        return f"{config['work_dir']}/databases/{genome}_transMap_psl_metrics.done"
    if "txTM" in modes:
        return f"{config['work_dir']}/databases/{genome}_txTM_psl_metrics.done"
    return f"{config['work_dir']}/.setup_done"


rule store_psl_metrics_txTM:
    """
    Store PSL-derived AlnCoverage/AlnIdentity for txTM-mode transcripts.
    This avoids sparse DB metrics when sequence-pair evaluation is skipped.
    """
    input:
        psl=f"{config['work_dir']}/txTM/{{genome}}_filtered.psl",
        # The per-genome DB is a shared, mutable container written by many later
        # stages; freshness is tracked via the per-stage *_psl_metrics.done markers,
        # not the DB mtime. ancient() stops its bumped mtime from falsely marking
        # this rule stale and cascading a consensus rerun.
        db_path=ancient(f"{config['work_dir']}/databases/{{genome}}.db"),
        ref_gp=f"{config['work_dir']}/reference/{config['ref_genome']}.gp",
        # Store after evaluate_transcripts(txTM), which replaces the
        # mRNA_txTM_Metrics table; otherwise job order decides what survives.
        txTM_evaluated=f"{config['work_dir']}/databases/{{genome}}_txTM_evaluation.done",
    output:
        done=touch(f"{config['work_dir']}/databases/{{genome}}_txTM_psl_metrics.done")
    wildcard_constraints:
        genome = TXTM_GENOME_WC
    run:
        shell(
            "python -m cat.store_psl_metrics "
            f"--db-path {input.db_path} "
            f"--psl {input.psl} "
            "--mode txTM "
            f"--ref-gp {input.ref_gp} "
            f"&& touch {output.done}"
        )


rule store_psl_metrics_transMap:
    """Store PSL-derived AlnCoverage/AlnIdentity for transMap-mode transcripts."""
    input:
        psl=f"{config['work_dir']}/transMap/{{genome}}_filtered.psl",
        # ancient(): DB mtime is not a valid rerun trigger (shared mutable container);
        # freshness is tracked by the *_psl_metrics.done markers.
        db_path=ancient(f"{config['work_dir']}/databases/{{genome}}.db"),
        ref_gp=f"{config['work_dir']}/reference/{config['ref_genome']}.gp",
        prior_txTM=psl_metrics_prior_after_txTM,
        # Store after evaluate_transcripts(transMap), which replaces the
        # mRNA_transMap_Metrics table; otherwise job order decides what survives.
        transMap_evaluated=f"{config['work_dir']}/databases/{{genome}}_transMap_evaluation.done",
    output:
        done=touch(f"{config['work_dir']}/databases/{{genome}}_transMap_psl_metrics.done")
    wildcard_constraints:
        genome = ANNOTATION_GENOME_WC
    run:
        shell(
            "python -m cat.store_psl_metrics "
            f"--db-path {input.db_path} "
            f"--psl {input.psl} "
            "--mode transMap "
            f"--ref-gp {input.ref_gp} "
            f"&& touch {output.done}"
        )


rule store_psl_metrics_transMap_pairwise:
    """Store PSL-derived AlnCoverage/AlnIdentity for transMap_pairwise transcripts."""
    input:
        psl=f"{config['work_dir']}/transMap_pairwise/{{genome}}_filtered.psl",
        # ancient(): DB mtime is not a valid rerun trigger (shared mutable container);
        # freshness is tracked by the *_psl_metrics.done markers.
        db_path=ancient(f"{config['work_dir']}/databases/{{genome}}.db"),
        ref_gp=f"{config['work_dir']}/reference/{config['ref_genome']}.gp",
        prior_transMap=f"{config['work_dir']}/databases/{{genome}}_transMap_psl_metrics.done",
        # Store after evaluate_transcripts(transMap_pairwise), which replaces the
        # mRNA_transMap_pairwise_Metrics table; otherwise job order decides what survives.
        transMap_pairwise_evaluated=f"{config['work_dir']}/databases/{{genome}}_transMap_pairwise_evaluation.done",
    output:
        done=touch(f"{config['work_dir']}/databases/{{genome}}_transMap_pairwise_psl_metrics.done")
    wildcard_constraints:
        genome = ANNOTATION_GENOME_WC
    run:
        shell(
            "python -m cat.store_psl_metrics "
            f"--db-path {input.db_path} "
            f"--psl {input.psl} "
            "--mode transMap_pairwise "
            f"--ref-gp {input.ref_gp} "
            f"&& touch {output.done}"
        )

rule generate_augMP_psl:
    """
    Generate a REAL PSL for augMP transcripts by mapping each
    ``augMP-<source>[_<copy>]`` AlignmentId back to its miniprot source PSL row
    (real alignment statistics from the cg:Z: CIGAR + AS/np/ms tags).

    Replaces the previous ``generate_augMP_fake_psl`` rule, which used
    ``genePredToFakePsl`` to assign every augMP record 100 % cov / 100 % id.
    augMP records that have no matching miniprot PSL row are simply omitted
    from the output — they will stay NaN in the DB and be filtered honestly by
    the consensus stage (no synthetic perfect metrics anywhere).

    Must run after fix_augmp_gene_names so the augMP genePred is populated
    (an early run against an empty GP produced a 0-byte PSL and stale metrics).
    """
    input:
        gp=f"{config['work_dir']}/augustus/{{genome}}_augMP.raw.gp",
        miniprot_psl=ancient(f"{config['work_dir']}/miniprot/{{genome}}_miniprot.psl"),
        augmp_fix=f"{config['work_dir']}/databases/{{genome}}_augMP_gene_names_fixed.done",
    output:
        psl=f"{config['work_dir']}/augustus/{{genome}}_augMP.raw.psl",
        # Sentinel so store_psl_metrics_augMP cannot run on a stale 0-byte PSL file.
        generated=f"{config['work_dir']}/databases/{{genome}}_augMP_psl_generated.done",
    wildcard_constraints:
        genome = AUGMP_GENOME_WC
    log:
        f"{config['work_dir']}/logs/generate_augMP_psl/{{genome}}.log"
    shell:
        """
        rm -f {output.psl}
        python -m cat.generate_augMP_psl \
            --augmp-gp {input.gp} \
            --miniprot-psl {input.miniprot_psl} \
            --out-psl {output.psl} > {log} 2>&1
        n_gp=$(grep -c '^augMP-' {input.gp} || true)
        n_psl=$(wc -l < {output.psl} | tr -d ' ')
        if [ "$n_gp" -gt 0 ] && [ "$n_psl" -eq 0 ]; then
            echo "ERROR: {output.psl} is empty but {input.gp} has $n_gp augMP records" >> {log}
            exit 1
        fi
        echo "gp_augMP=$n_gp psl_lines=$n_psl" > {output.generated}
        """


rule filter_augMP:
    """Collapse within-locus augMP redundancy BEFORE consensus (filter_augMP.py).

    miniprot is run permissively so every paralog / lineage-specific copy is
    found; that means one genomic copy is hit by many homologous DB proteins, each
    producing its own near-identical augMP model. Those pileups (up to ~500 models
    on a single locus, 826k genome-wide) make consensus intractable. This rule
    keeps the best model per distinct gene structure per locus, so distinct copies
    (distinct coordinates/structures) are all preserved while pure redundancy is
    removed. Produces the canonical ``_augMP.gp``/``_augMP.psl`` consumed by
    align_transcripts, evaluate_transcripts, store_psl_metrics_augMP and consensus.
    """
    input:
        # Not ancient(): a new augMP run must reach consensus. With ancient() the
        # canonical augMP.gp/psl stayed at the previous run (found 2026-10-14).
        raw_gp=f"{config['work_dir']}/augustus/{{genome}}_augMP.raw.gp",
        raw_psl=f"{config['work_dir']}/augustus/{{genome}}_augMP.raw.psl",
        generated=ancient(f"{config['work_dir']}/databases/{{genome}}_augMP_psl_generated.done"),
        augmp_fix=ancient(f"{config['work_dir']}/databases/{{genome}}_augMP_gene_names_fixed.done"),
    output:
        gp=f"{config['work_dir']}/augustus/{{genome}}_augMP.gp",
        psl=f"{config['work_dir']}/augustus/{{genome}}_augMP.psl",
    wildcard_constraints:
        genome = AUGMP_GENOME_WC
    params:
        disabled_flag="" if rcfg("augMP_filter_enabled", True) else "--disabled",
        max_per_locus=rcfg("augMP_filter_max_models_per_locus", 25),
        structure_round=config.get("augMP_filter_structure_round_bp", 10),
        single_round=config.get("augMP_filter_single_exon_round_bp", 50),
        single_min_cov=config.get("augMP_filter_single_exon_min_coverage", 0.0),
    log:
        f"{config['work_dir']}/logs/filter_augMP/{{genome}}.log"
    shell:
        """
        python -m cat.filter_augMP \
            --in-gp {input.raw_gp} \
            --in-psl {input.raw_psl} \
            --out-gp {output.gp} \
            --out-psl {output.psl} \
            --max-models-per-locus {params.max_per_locus} \
            --structure-round-bp {params.structure_round} \
            --single-exon-round-bp {params.single_round} \
            --single-exon-min-coverage {params.single_min_cov} \
            {params.disabled_flag} > {log} 2>&1
        """


rule store_psl_metrics_augMP:
    """Store REAL PSL-derived AlnCoverage/AlnIdentity for augMP-mode transcripts."""
    input:
        psl=f"{config['work_dir']}/augustus/{{genome}}_augMP.psl",
        generated=f"{config['work_dir']}/databases/{{genome}}_augMP_psl_generated.done",
        augmp_gp=f"{config['work_dir']}/augustus/{{genome}}_augMP.gp",
        # ancient(): DB mtime is not a valid rerun trigger (shared mutable container);
        # freshness is tracked by the *_psl_metrics.done markers.
        db_path=ancient(f"{config['work_dir']}/databases/{{genome}}.db"),
        ref_gp=f"{config['work_dir']}/reference/{config['ref_genome']}.gp",
        prior_upstream=psl_metrics_prior_for_augMP,
        # evaluate_transcripts(augMP) rewrites mRNA_augMP_Metrics (empty: augMP
        # models have no reference transcript to align to). Store after it, or
        # the stored PSL metrics are wiped depending on job order.
        augmp_evaluated=f"{config['work_dir']}/databases/{{genome}}_augMP_evaluation.done",
    output:
        done=f"{config['work_dir']}/databases/{{genome}}_augMP_psl_metrics.done"
    wildcard_constraints:
        genome = AUGMP_GENOME_WC
    shell:
        """
        set -euo pipefail
        n_gp=$(grep -c '^augMP-' {input.augmp_gp} || true)
        n_psl=$(wc -l < {input.psl} | tr -d ' ')
        if [ "$n_gp" -gt 0 ] && [ "$n_psl" -eq 0 ]; then
            echo "ERROR: augMP PSL empty — rerun generate_augMP_psl (missing {input.generated})" >&2
            exit 1
        fi
        python -m cat.store_psl_metrics \
            --db-path {input.db_path} \
            --psl {input.psl} \
            --mode augMP \
            --ref-gp {input.ref_gp}
        echo "stored_augMP_psl_metrics n_psl=$n_psl" > {output.done}
        """


rule filter_miniprot:
    """Collapse raw miniprot genePreds for consensus (same de-dup as filter_augMP).

    augMP can collapse a real multi-exon protein hit into a short local ORF
    (softmasking / conflicting hints). Feeding the filtered miniprot models
    themselves lets consensus keep those loci. Names are prefixed ``miniprot-``
    so they are distinct from Augustus ``augMP-`` IDs. Not an alignment mode:
    protein-space PSL from the converter is stored directly, no BLAT.
    """
    input:
        raw_gp=f"{config['work_dir']}/miniprot/{{genome}}_miniprot.gp",
        raw_psl=f"{config['work_dir']}/miniprot/{{genome}}_miniprot.psl",
    output:
        gp=f"{config['work_dir']}/miniprot/{{genome}}_miniprot_consensus.gp",
        psl=f"{config['work_dir']}/miniprot/{{genome}}_miniprot_consensus.psl",
    wildcard_constraints:
        genome = AUGMP_GENOME_WC
    params:
        max_per_locus=rcfg("augMP_filter_max_models_per_locus", 25),
        structure_round=config.get("augMP_filter_structure_round_bp", 10),
        single_round=config.get("augMP_filter_single_exon_round_bp", 50),
        min_cov=rcfg("miniprot_consensus_min_coverage", 0.80),
        min_id=rcfg("miniprot_consensus_min_identity", 0.80),
    log:
        f"{config['work_dir']}/logs/filter_miniprot/{{genome}}.log"
    shell:
        """
        python -m cat.filter_augMP \
            --in-gp {input.raw_gp} \
            --in-psl {input.raw_psl} \
            --out-gp {output.gp} \
            --out-psl {output.psl} \
            --max-models-per-locus {params.max_per_locus} \
            --structure-round-bp {params.structure_round} \
            --single-exon-round-bp {params.single_round} \
            --min-coverage {params.min_cov} \
            --min-identity {params.min_id} \
            --name-prefix miniprot- > {log} 2>&1
        """


rule store_psl_metrics_miniprot:
    """Store protein-space AlnCoverage/AlnIdentity for consensus miniprot models."""
    input:
        psl=f"{config['work_dir']}/miniprot/{{genome}}_miniprot_consensus.psl",
        gp=f"{config['work_dir']}/miniprot/{{genome}}_miniprot_consensus.gp",
        db_path=ancient(f"{config['work_dir']}/databases/{{genome}}.db"),
        ref_gp=f"{config['work_dir']}/reference/{config['ref_genome']}.gp",
        prior_augmp=lambda w: (
            f"{config['work_dir']}/databases/{w.genome}_augMP_psl_metrics.done"
            if w.genome in AUGMP_GENOMES else f"{config['work_dir']}/.setup_done"
        ),
    output:
        done=f"{config['work_dir']}/databases/{{genome}}_miniprot_psl_metrics.done"
    wildcard_constraints:
        genome = AUGMP_GENOME_WC
    shell:
        """
        set -euo pipefail
        python -m cat.store_psl_metrics \
            --db-path {input.db_path} \
            --psl {input.psl} \
            --mode miniprot \
            --ref-gp {input.ref_gp}
        echo "stored_miniprot_psl_metrics" > {output.done}
        """

rule generate_consensus:
    """
    Submits consensus generation as a SLURM job to process each genome.
    Similar to how the run_transcript_map (txTM) rule is run, this creates and submits a SLURM job script.
    """
    input:
        unpack(get_consensus_inputs)
    output:
        gp=f"{config['work_dir']}/consensus_gene_set/{{genome}}_consensus.gp",
        gp_info=f"{config['work_dir']}/consensus_gene_set/{{genome}}_consensus.gp_info",
        gff3=f"{config['work_dir']}/consensus_gene_set/{{genome}}_consensus.gff3",
        fasta=f"{config['work_dir']}/consensus_gene_set/{{genome}}_consensus.fasta",
        protein_fasta=f"{config['work_dir']}/consensus_gene_set/{{genome}}_consensus_protein.fasta",
        metrics_json=f"{config['work_dir']}/consensus_gene_set/{{genome}}_consensus.json",
        done=touch(f"{config['work_dir']}/{{genome}}_consensus.done")
    wildcard_constraints:
        genome = ANNOTATION_GENOME_WC
    log:
        f"{config['work_dir']}/logs/consensus/{{genome}}.log"
    threads: 1 if IS_CLUSTER else get_local_res("generate_consensus", "threads")
    resources:
        mem_gb=snk_mem_gb("generate_consensus"),
        time_h=snk_time_h("generate_consensus"),
        job_id=lambda wildcards, attempt: f"consensus-submit-{wildcards.genome}-{attempt}"
    run:
        import os
        import subprocess
        import time

        # Get paths and variables
        work_dir = config['work_dir']
        genome = wildcards.genome
        job_script = f"{work_dir}/consensus_gene_set/{genome}_consensus_job.sh"

        cpus = job_cpus("generate_consensus", threads)

        # Get active modes and build denovo_tx_modes argument
        active_modes = get_active_modes_for_wildcards(wildcards)
        denovo_modes = [m for m in active_modes if m in ['augPB', 'strg']]
        denovo_tx_modes_arg = f"--denovo-tx-modes {' '.join(denovo_modes)}" if denovo_modes else ""

        # Build BAM file arguments for real RNA-seq support computation
        genome_data = config.get("transcriptomic_data", {}).get(genome, {})
        rnaseq_bams = genome_data.get("bam", []) + genome_data.get("intronbam", [])
        isoseq_bams = genome_data.get("isoseq_bam", [])
        bam_args = f"--bam-files {' '.join(rnaseq_bams)}" if rnaseq_bams else ""
        isoseq_bam_args = f"--isoseq-bam-files {' '.join(isoseq_bams)}" if isoseq_bams else ""
        ref_gp_arg = f"--ref-gp {input.ref_gp}"

        # Build gp-list argument
        gp_list_str = ' '.join(input.gp_list)

        # Build optional flag arguments
        optional_flags = []
        if config.get("denovo_ignore_novel_genes", False):
            optional_flags.append("--denovo-ignore-novel-genes")
        if config.get("denovo_only_novel_genes", False):
            optional_flags.append("--denovo-only-novel-genes")
        if rcfg("denovo_allow_unsupported", False):
            optional_flags.append("--denovo-allow-unsupported")
        if config.get("denovo_allow_bad_annot_or_tm", False):
            optional_flags.append("--denovo-allow-bad-annot-or-tm")
        if config.get("denovo_allow_novel_ends", False):
            optional_flags.append("--denovo-allow-novel-ends")
        if config.get("require_pacbio_support", False):
            optional_flags.append("--require-pacbio-support")
        if len(RNASEQ_GENOMES) > 0:
            optional_flags.append("--hints-db-has-rnaseq")
        # rebuild_consensus in config is documentation only; regen via rm outputs + --forcerun
        if config.get("filter_overlapping_genes", False):
            optional_flags.append("--filter-overlapping-genes")
        if config.get("filter_spurious_pc_overlaps_not_in_reference", False):
            optional_flags.append("--filter-spurious-pc-overlaps-not-in-reference")
        if cfg_bool(config.get("dedupe_shared_exon_genes", False)):
            optional_flags.append("--dedupe-shared-exon-genes")
        if config.get("in_species_rna_support_only", False):
            optional_flags.append("--in-species-rna-support-only")
        if not config.get("consensus_postprocess", True):
            optional_flags.append("--no-consensus-postprocess")
        if config.get("protein_fasta") or _PROTEIN_DB_CFG:
            optional_flags.append(f"--seleno-protein-fasta {PROTEIN_FASTA}")
        optional_flags.append(
            f"--fragment-copy-max-ratio {rcfg('fragment_copy_max_ratio', 0.5)} "
            f"--fragment-copy-full-ratio {rcfg('fragment_copy_full_ratio', 0.8)}"
        )

        optional_flags_str = ' '.join(optional_flags) if optional_flags else ""

        script_content = build_sbatch_header(
            "generate_consensus",
            f"consensus-{genome}",
            f"{work_dir}/logs/consensus/{genome}_slurm.out",
            f"{work_dir}/logs/consensus/{genome}_slurm.err"
        ) + f"""
# Run consensus_runner.py with the specified parameters
python -m cat.consensus_runner \\
    --gp-list {gp_list_str} \\
    --db-path {input.db_path} \\
    --ref-db-path {input.ref_db_path} \\
    --fasta {input.fasta} \\
    --genome {genome} \\
    --consensus-gp {output.gp} \\
    --consensus-gp-info {output.gp_info} \\
    --consensus-gff3 {output.gff3} \\
    --consensus-fasta {output.fasta} \\
    --protein-fasta {output.protein_fasta} \\
    --metrics-json {output.metrics_json} \\
    --intron-rnaseq-support {config.get("intron_rnaseq_support", 0)} \\
    --exon-rnaseq-support {config.get("exon_rnaseq_support", 0)} \\
    --intron-annot-support {config.get("intron_annot_support", 0)} \\
    --exon-annot-support {config.get("exon_annot_support", 0)} \\
    --original-intron-support {config.get("original_intron_support", 0)} \\
    --cnv-score-similarity {rcfg("cnv_score_similarity", 0.80)} \\
    --fragment-max-coverage {rcfg("consensus_fragment_max_coverage", 30.0)} \\
    --fragment-max-identity {rcfg("consensus_fragment_max_identity", 30.0)} \\
    {"--keep-protein-only-novel " if rcfg("keep_protein_only_novel", True) else "--no-keep-protein-only-novel "}\\
    {f"--protein-novel-min-coverage {rcfg('protein_novel_min_coverage', 0.0)} --protein-novel-min-identity {rcfg('protein_novel_min_identity', 0.0)} --protein-novel-min-exons {rcfg('protein_novel_min_exons', 2)} --protein-novel-min-cds-aa {rcfg('protein_novel_min_cds_aa', 100)} " if rcfg("keep_protein_only_novel", True) else ""}\\
    {"--protein-novel-keep-overlapping " if rcfg("protein_novel_keep_overlapping", False) else ""}\\
    {f"--rescue-expressed-noncoding-to-pc --rescue-expressed-min-cds-aa {rcfg('rescue_expressed_min_cds_aa', 100)} " if rcfg("rescue_expressed_noncoding_to_pc", True) else ""}\\
    {"--rescue-expressed-allow-single-exon " if rcfg("rescue_expressed_allow_single_exon", False) else ""}\\
    {"" if rcfg("rescue_noncoding_require_protein_evidence", True) else "--no-rescue-noncoding-require-protein-evidence "}\\
    {f"--rescue-dropped-augMP --rescue-augMP-min-exons {rcfg('rescue_augMP_min_exons', 2)} --rescue-augMP-min-cds-aa {rcfg('rescue_augMP_min_cds_aa', 100)} --rescue-augMP-single-exon-min-cds-aa {rcfg('rescue_augMP_single_exon_min_cds_aa', 300)} --rescue-augMP-min-coverage {rcfg('rescue_augMP_min_coverage', 0.0)} --rescue-augMP-min-identity {rcfg('rescue_augMP_min_identity', 0.0)} " if rcfg("rescue_dropped_augMP", True) else ""}\\
    {"--rescue-augMP-novels " if rcfg("rescue_augMP_novels", True) else ""}\\
    {"--protein-novel-as-coding " if rcfg("protein_novel_as_coding", False) else ""}\\
    --txTM-min-coverage {rcfg("txTM_min_coverage", 0.0)} \\
    {"--txTM-strict-metrics " if rcfg("txTM_strict_metrics", False) else ""}\\
    --txTM-min-coverage-no-transmap {rcfg("txTM_min_coverage_no_transmap", 80)} \\
    {"--txTM-strict-metrics-no-transmap " if rcfg("txTM_strict_metrics_no_transmap", True) else "--no-txTM-strict-metrics-no-transmap "}\\
    {f"--txTM-min-coverage-noncoding {config['txTM_min_coverage_noncoding']} " if config.get("txTM_min_coverage_noncoding") is not None else ""}\\
    {f"--txTM-min-coverage-no-transmap-noncoding {config['txTM_min_coverage_no_transmap_noncoding']} " if config.get("txTM_min_coverage_no_transmap_noncoding") is not None else ""}\\
    {"--txTM-strict-metrics-no-transmap-noncoding " if config.get("txTM_strict_metrics_no_transmap_noncoding") else ""}\\
    {"--no-txTM-strict-metrics-no-transmap-noncoding " if config.get("txTM_strict_metrics_no_transmap_noncoding") is False else ""}\\
    --augMP-min-coverage-no-anchor {rcfg("augMP_min_coverage_no_anchor", 80)} \\
    {"--augMP-strict-metrics-no-anchor " if rcfg("augMP_strict_metrics_no_anchor", True) else "--no-augMP-strict-metrics-no-anchor "}\\
    --txTM-transmap-anchor-overlap {rcfg("txTM_transmap_anchor_overlap", 0.25)} \\
    --min-pc-len-ratio-txTM-only-rescue {rcfg("min_pc_len_ratio_txTM_only_rescue", rcfg("min_pc_len_ratio_vs_reference", 0.4))} \\
    {"--no-rescue-reference-isoforms " if not config.get("rescue_reference_isoforms", True) else ""}\\
    {"--no-rescue-reference-noncoding-genes " if not config.get("rescue_reference_noncoding_genes", True) else ""}\\
    {"--no-rescue-alternative-isoforms " if not config.get("rescue_alternative_isoforms", True) else ""}\\
    --rescue-min-txTM-coverage {rcfg("rescue_min_txTM_coverage", 80)} \\
    --rescue-min-txTM-coverage-noncoding {rcfg("rescue_min_txTM_coverage_noncoding", 50)} \\
    --min-nc-len-ratio-txTM-only-rescue {rcfg("min_nc_len_ratio_txTM_only_rescue", 0.25)} \\
    --denovo-num-introns {config.get("denovo_num_introns", 1)} \\
    --denovo-splice-support {config.get("denovo_splice_support", 1)} \\
    --denovo-exon-support {config.get("denovo_exon_support", 1)} \\
    --denovo-novel-end-distance {config.get("denovo_novel_end_distance", 0)} \\
    --strg-min-single-exon-len {config.get("strg_min_single_exon_len", 500)} \\
    --disregard-long-mode-ratio {config.get("disregard_long_mode_ratio", 2.0)} \\
    --disregard-long-mode-min-bp {config.get("disregard_long_mode_min_bp", 50000)} \\
    --min-pc-len-ratio-vs-reference {rcfg("min_pc_len_ratio_vs_reference", 0.4)} \\
    --postprocess-min-introns-low-support {config.get("postprocess_min_introns_low_support", 3)} \\
    --postprocess-low-support-fraction {rcfg("postprocess_low_support_fraction", 0.3)} \\
    --postprocess-augpb-chimera-exon-ratio {config.get("postprocess_augpb_chimera_exon_ratio", 1.5)} \\
    --num-workers {cpus} \\
    {denovo_tx_modes_arg} \\
    {bam_args} \\
    {isoseq_bam_args} \\
    {ref_gp_arg} \\
    {optional_flags_str}

# Drop per-genome scratch that consensus no longer needs. Kept products
# (genePreds, PAF, chains, alignment PSLs, consensus) are untouched.
if [ "{int(CLEAN_INTERMEDIATES)}" = "1" ]; then
    rm -rf {work_dir}/toil_job_stores/align_transcripts_{genome}_* \\
           {work_dir}/toil_job_stores/{genome}_hints \\
           {work_dir}/augustus_mp_temp_{genome} \\
           {work_dir}/augustus_parallel_temp_{genome} \\
           {work_dir}/augustus_pb_parallel_temp_{genome} \\
           {work_dir}/miniprot/{genome}_minisplice_chrom_fasta \\
           {work_dir}/miniprot/{genome}_minisplice_by_chrom
fi
"""

        with open(log[0], 'a') as log_file:
            log_file.write(f"Submitting consensus job for {genome}...\n")
            run_or_submit(
                script_content,
                job_script,
                [output.gp, output.metrics_json],
                log_file,
                "generate_consensus",
                max_wait_s=timeout_s("generate_consensus")
            )

            # Post-submission stability check (cluster mode only): wait for output
            # files to stabilise in size before Snakemake considers the rule done.
            if IS_CLUSTER:
                check_interval = 30
                last_size = -1
                stable_count = 0
                required_stable_checks = 2

                for _ in range(20):  # up to ~10 minutes of extra checks
                    if os.path.exists(output.gp) and os.path.exists(output.metrics_json):
                        gp_size = os.path.getsize(output.gp)
                        json_size = os.path.getsize(output.metrics_json)
                        if gp_size > 0 and json_size > 0:
                            current_size = gp_size + json_size
                            if current_size == last_size:
                                stable_count += 1
                                if stable_count >= required_stable_checks:
                                    log_file.write(f"Consensus output for {genome} validated (stable sizes)\n")
                                    break
                            else:
                                stable_count = 0
                                last_size = current_size
                    time.sleep(check_interval)


rule protein_refine_consensus:
    """Correct consensus CDS and names from exclusive miniprot protein hits.

    Shrinks chimeric models, completes truncated KRAB–ZF (and similar) loci,
    reassigns source_gene_common_name when another peptide is clearly better,
    and rescues unused reference genes whose protein hit sits in a clean gap.
    """
    input:
        unpack(protein_refine_inputs)
    output:
        gp=f"{config['work_dir']}/consensus_gene_set/{{genome}}_consensus_refined.gp",
        gp_info=f"{config['work_dir']}/consensus_gene_set/{{genome}}_consensus_refined.gp_info",
        gff3=f"{config['work_dir']}/consensus_gene_set/{{genome}}_consensus_refined.gff3",
        fasta=f"{config['work_dir']}/consensus_gene_set/{{genome}}_consensus_refined.fasta",
        protein_fasta=f"{config['work_dir']}/consensus_gene_set/{{genome}}_consensus_refined_protein.fasta",
        metrics_json=f"{config['work_dir']}/consensus_gene_set/{{genome}}_consensus_refined.json",
        done=touch(f"{config['work_dir']}/{{genome}}_protein_refine.done"),
    wildcard_constraints:
        genome = ANNOTATION_GENOME_WC
    log:
        f"{config['work_dir']}/logs/consensus/{{genome}}_protein_refine.log"
    threads: 1 if IS_CLUSTER else get_local_res("protein_refine", "threads")
    resources:
        mem_gb=snk_mem_gb("protein_refine"),
        time_h=snk_time_h("protein_refine"),
        job_id=lambda wildcards, attempt: f"protein-refine-submit-{wildcards.genome}-{attempt}"
    run:
        work_dir = config["work_dir"]
        genome = wildcards.genome
        job_script = f"{work_dir}/consensus_gene_set/{genome}_protein_refine_job.sh"
        paf = getattr(input, "paf", "") or ""
        copy_flag = ""
        if (not PROTEIN_REFINE) or (not paf):
            copy_flag = "--copy-through"
        paf_arg = f"--miniprot-paf {paf}" if paf else ""
        dedupe_flag = "--dedupe-shared-exon-genes" if cfg_bool(config.get("dedupe_shared_exon_genes", False)) else ""
        script_content = build_sbatch_header(
            "protein_refine",
            f"protein-refine-{genome}",
            f"{work_dir}/logs/consensus/{genome}_protein_refine_slurm.out",
            f"{work_dir}/logs/consensus/{genome}_protein_refine_slurm.err",
        ) + f"""
echo "protein_refine for: {genome}"
echo "Start time: $(date)"
python -m cat.protein_refine \\
    --genome {genome} \\
    --consensus-gp {input.gp} \\
    --consensus-gp-info {input.gp_info} \\
    --consensus-gff3 {input.gff3} \\
    --consensus-fasta {input.fasta} \\
    --consensus-protein-fasta {input.protein_fasta} \\
    --consensus-metrics-json {input.metrics_json} \\
    {paf_arg} \\
    --protein-fasta {input.query_fa} \\
    --ref-gp-attrs {input.ref_gp_attrs} \\
    --ref-gp {input.ref_gp} \\
    --fasta {input.genome_fa} \\
    --output-gp {output.gp} \\
    --output-gp-info {output.gp_info} \\
    --output-gff3 {output.gff3} \\
    --output-fasta {output.fasta} \\
    --output-protein-fasta {output.protein_fasta} \\
    --output-metrics-json {output.metrics_json} \\
    {dedupe_flag} \\
    {copy_flag}
echo "protein_refine complete for {genome}"
echo "End time: $(date)"
"""
        with open(log[0], "a") as log_file:
            log_file.write(f"Submitting protein_refine job for {genome}...\n")
            run_or_submit(
                script_content,
                job_script,
                [output.gp, output.gp_info, output.gff3],
                log_file,
                "protein_refine",
                max_wait_s=timeout_s("protein_refine"),
            )


rule annotate_novel_genes:
    """
    For each novel gene (transcript_class == 'putative_novel') in the consensus
    gene set, runs DIAMOND blastp against reference proteins and assigns a
    'paralog of GENE_NAME' description. Produces annotated GFF3 and gp_info
    files alongside the standard consensus outputs.
    """
    input:
        protein_fasta   = f"{config['work_dir']}/consensus_gene_set/{{genome}}_consensus_refined_protein.fasta",
        gp_info         = f"{config['work_dir']}/consensus_gene_set/{{genome}}_consensus_refined.gp_info",
        gff3            = f"{config['work_dir']}/consensus_gene_set/{{genome}}_consensus_refined.gff3",
        gp              = f"{config['work_dir']}/consensus_gene_set/{{genome}}_consensus_refined.gp",
        metrics_json    = f"{config['work_dir']}/consensus_gene_set/{{genome}}_consensus_refined.json",
        ref_gtf         = WORK_DIR / f"reference/{REF_GENOME}.gtf",
        ref_fasta       = WORK_DIR / f"genome_files/{REF_GENOME}.fa",
        ref_gp_attrs    = WORK_DIR / f"reference/{REF_GENOME}.gp_attrs",
        # close_relative evidence search is off: in the human negative control it
        # promoted ~530 repeat-derived ORFs (2026-10-14). Re-enable by passing
        # --evidence-protein-fasta {input.evidence_fa} once the rule is fixed.
        evidence_fa     = lambda wc: protein_fasta_for(wc.genome),
        # cat.evidence_rules inputs, only for genomes in close_relative_taxids
        ev_paf          = lambda wc: [f"{config['work_dir']}/miniprot/{wc.genome}_miniprot.paf"] if close_taxids_for(wc.genome) else [],
        ev_miniprot_gp  = lambda wc: [f"{config['work_dir']}/miniprot/{wc.genome}_miniprot_consensus.gp"] if close_taxids_for(wc.genome) else [],
        ev_genome_fa    = lambda wc: [f"{config['work_dir']}/genome_files/{wc.genome}.fa"] if close_taxids_for(wc.genome) else [],
    output:
        gff3    = f"{config['work_dir']}/consensus_gene_set/{{genome}}_consensus_novel_annotated.gff3",
        gp_info = f"{config['work_dir']}/consensus_gene_set/{{genome}}_consensus_novel_annotated.gp_info",
        gp      = f"{config['work_dir']}/consensus_gene_set/{{genome}}_consensus_novel_annotated.gp",
        metrics_json = f"{config['work_dir']}/consensus_gene_set/{{genome}}_consensus_novel_annotated.json",
        done    = touch(f"{config['work_dir']}/{{genome}}_novel_annotation.done"),
    wildcard_constraints:
        # Must cover ANNOTATION_GENOMES (targets + ancestors): gene_family_report
        # consumes *_consensus_novel_annotated.* for every annotated genome.
        genome = ANNOTATION_GENOME_WC
    log:
        f"{config['work_dir']}/logs/consensus/{{genome}}_novel_annotation.log"
    threads: 1 if IS_CLUSTER else get_local_res("annotate_novel_genes", "threads")
    resources:
        mem_gb=snk_mem_gb("annotate_novel_genes"),
        time_h=snk_time_h("annotate_novel_genes"),
        job_id  = lambda wildcards, attempt: f"novel-annot-submit-{wildcards.genome}-{attempt}"
    run:
        import os
        import subprocess
        import time

        work_dir = config['work_dir']
        genome   = wildcards.genome
        job_script = f"{work_dir}/consensus_gene_set/{genome}_novel_annotation_job.sh"
        cpus = job_cpus("annotate_novel_genes", threads)

        novel_evalue     = config.get('novel_annotation_evalue', 1e-3)
        novel_min_id     = config.get('novel_annotation_min_identity', 20.0)
        novel_min_qcov   = config.get('novel_annotation_min_query_cover', 20.0)
        novel_paralog_cap = config.get('novel_paralog_max_copies', 20)

        # Genomes with close relatives get cat.evidence_rules as a post-pass:
        # annotate_novel_genes writes *.pre files that evidence_rules rewrites.
        close_taxids = close_taxids_for(genome)
        pre = ".pre" if close_taxids else ""
        evidence_step = ""
        if close_taxids:
            evidence_step = f"""
set -o pipefail
python -m cat.evidence_rules \\
    --gp             {output.gp}.pre \\
    --gp-info        {output.gp_info}.pre \\
    --gff3           {output.gff3}.pre \\
    --output-gp      {output.gp} \\
    --output-gp-info {output.gp_info} \\
    --output-gff3    {output.gff3} \\
    --genome-fasta   {input.ev_genome_fa} \\
    --miniprot-paf   {input.ev_paf} \\
    --miniprot-gp    {input.ev_miniprot_gp} \\
    --protein-db     {input.evidence_fa} \\
    --close-taxids   {close_taxids} \\
    --ref-gp-attrs   {input.ref_gp_attrs} \\
    --ref-gp         {work_dir}/reference/{REF_GENOME}.gp \\
    --report         {work_dir}/consensus_gene_set/{genome}_evidence_rules.txt \\
    2>&1 | tee -a {log[0]}
rm -f {output.gp}.pre {output.gp_info}.pre {output.gff3}.pre
"""

        script_content = build_sbatch_header(
            "annotate_novel_genes",
            f"novel-annot-{genome}",
            f"{work_dir}/logs/consensus/{genome}_novel_annotation_slurm.out",
            f"{work_dir}/logs/consensus/{genome}_novel_annotation_slurm.err"
        ) + f"""
echo "Annotating novel genes for: {genome}"
echo "Job ID: ${{SLURM_JOB_ID:-${{JOB_ID:-$$}}}}"
echo "Node: $(hostname)"
echo "Start time: $(date)"

python -m cat.annotate_novel_genes \\
    --consensus-protein-fasta {input.protein_fasta} \\
    --consensus-gp-info       {input.gp_info} \\
    --consensus-gff3          {input.gff3} \\
    --consensus-gp            {input.gp} \\
    --ref-gtf                 {input.ref_gtf} \\
    --ref-fasta               {input.ref_fasta} \\
    --ref-gp-attrs            {input.ref_gp_attrs} \\
    --output-gff3             {output.gff3}{pre} \\
    --output-gp-info          {output.gp_info}{pre} \\
    --output-gp               {output.gp}{pre} \\
    --consensus-metrics-json  {input.metrics_json} \\
    --output-metrics-json     {output.metrics_json} \\
    --novel-paralog-max-copies {novel_paralog_cap} \\
    --threads                 {cpus} \\
    --evalue                  {novel_evalue} \\
    --min-identity            {novel_min_id} \\
    --min-query-cover         {novel_min_qcov} \\
    2>&1 | tee -a {log[0]}
{evidence_step}
echo "Novel gene annotation complete for {genome}"
echo "End time: $(date)"
"""

        with open(log[0], 'a') as log_file:
            log_file.write(f"Submitting novel gene annotation job for {genome}...\n")
            run_or_submit(
                script_content,
                job_script,
                [output.gff3, output.gp_info, output.gp, output.metrics_json],
                log_file,
                "annotate_novel_genes",
                max_wait_s=timeout_s("annotate_novel_genes")
            )


rule generate_plots:
    """Generate summary PDF plots from pipeline metrics."""
    input:
        annotation_done = expand(str(WORK_DIR / "{genome}_novel_annotation.done"), genome=TARGET_GENOMES),
        consensus_jsons = expand(str(WORK_DIR / "consensus_gene_set/{genome}_consensus_novel_annotated.json"), genome=TARGET_GENOMES),
        tm_jsons = expand(str(WORK_DIR / "transMap/{genome}_filter_tm_metrics.json"), genome=TARGET_GENOMES),
        dbs = expand(str(WORK_DIR / "databases/{genome}.db"), genome=TARGET_GENOMES),
        annotation_db = str(WORK_DIR / f"databases/{config['ref_genome']}.db")
    output:
        done = touch(str(WORK_DIR / "plots.done"))
    log:
        str(WORK_DIR / "logs/consensus/generate_plots.log")
    resources:
        mem_gb=snk_mem_gb("generate_plots"),

        time_h=1,
        job_id="generate-plots"
    run:
        import sys
        sys.argv = ['plots']

        tm_json_args = []
        for genome in TARGET_GENOMES:
            tm_json_args.extend(['--tm-jsons', genome,
                                 str(WORK_DIR / f"transMap/{genome}_filter_tm_metrics.json")])
        metrics_json_args = []
        for genome in TARGET_GENOMES:
            metrics_json_args.extend(['--metrics-jsons', genome,
                                      str(WORK_DIR / f"consensus_gene_set/{genome}_consensus_novel_annotated.json")])
        db_args = []
        for genome in TARGET_GENOMES:
            db_args.extend(['--dbs', genome,
                            str(WORK_DIR / f"databases/{genome}.db")])

        pb_genome_args = []
        if ISOSEQ_GENOMES:
            pb_genome_args = ['--pb-genomes'] + list(ISOSEQ_GENOMES)

        sys.argv = ['plots'] + tm_json_args + metrics_json_args + db_args + [
            '--annotation-db', str(WORK_DIR / f"databases/{config['ref_genome']}.db"),
            '--ordered-genomes'] + list(TARGET_GENOMES) + pb_genome_args + [
            '--out-dir', str(WORK_DIR / "plots")]

        import cat.plots
        cat.plots.main()


rule gene_family_report:
    """
    Protein-coding ortholog / paralog / gene-family expansion-contraction report.

    Reuses CAT2's projection-based orthology (every consensus transcript carries its
    reference `source_gene`) to build copy-number matrices and expansion/contraction
    calls straight from the finished consensus gene sets. Cheap, read-only, opt-out
    via `gene_family_report: false` in the config.
    """
    input:
        annotation_done = expand(str(WORK_DIR / "{genome}_novel_annotation.done"), genome=ANNOTATION_GENOMES),
        gp_infos = expand(str(WORK_DIR / "consensus_gene_set/{genome}_consensus_novel_annotated.gp_info"), genome=ANNOTATION_GENOMES),
        gps = expand(str(WORK_DIR / "consensus_gene_set/{genome}_consensus_novel_annotated.gp"), genome=ANNOTATION_GENOMES),
        annotation_db = str(WORK_DIR / f"databases/{config['ref_genome']}.db")
    output:
        done = touch(str(WORK_DIR / "gene_family_report.done"))
    log:
        str(WORK_DIR / "logs/consensus/gene_family_report.log")
    resources:
        mem_gb=snk_mem_gb("gene_family_report"),

        time_h=1,
        job_id="gene-family-report"
    params:
        script = str(CAT2_ROOT / "scripts/gene_family_analysis.py"),
        genomes = " ".join(ANNOTATION_GENOMES),
        hal = config["hal"],
        ref_genome = config["ref_genome"],
    shell:
        r"""
        MPLCONFIGDIR={WORK_DIR}/.mplcache \
        python {params.script} \
            --work-dir {WORK_DIR} \
            --ref-genome {params.ref_genome} \
            --genomes {params.genomes} \
            --hal {params.hal} > {log} 2>&1
        """


rule finish_pipeline:
    input:
        expand(str(WORK_DIR / "{genome}_consensus.done"), genome=ANNOTATION_GENOMES),
        expand(str(WORK_DIR / "{genome}_novel_annotation.done"), genome=ANNOTATION_GENOMES),
        str(WORK_DIR / "plots.done"),
        *( [str(WORK_DIR / "gene_family_report.done")]
           if config.get("gene_family_report", True) else [] )
    output:
        str(WORK_DIR / "pipeline.complete.done")
    resources:
        mem_gb=snk_mem_gb("finish_pipeline"),

        time_h=1,
        job_id="finish-pipeline"
    run:
        from snakemake.logging import logger
        logger.info("CAT comparative annotation pipeline has completed successfully!")
        logger.info("To view a detailed summary, run: snakemake --report report.html")
        
        with open(str(output[0]), 'w') as f:
            f.write("CAT pipeline completed successfully.\n")


rule cleanup_logs_and_done_files:
    input:
        str(WORK_DIR / "pipeline.complete.done")
    output:
        str(WORK_DIR / "cleanup.complete")
    resources:
        mem_gb=snk_mem_gb("cleanup_logs_and_done_files"),

        time_h=1,
        job_id="cleanup-logs-done"
    shell:
        """
        # Remove all .done files (including consensus.done files)
        find {WORK_DIR} -name "*.done" -type f -delete
        
        # Remove toil log files
        find {WORK_DIR} -name "toil_*.err.log" -type f -delete
        find {WORK_DIR} -name "toil_*.out.log" -type f -delete
        
        echo "Cleanup completed: All .done files and toil log files have been removed" > {output}
        """
