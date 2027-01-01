# test.smk — Test wrapper for emseq.smk (core processing)
# Tangled from emseq.org; do not edit directly.
import os

configfile: "config/test.yaml"

def resolve_config_paths(config_dict):
    for k, v in config_dict.items():
        if isinstance(v, str):
            config_dict[k] = os.path.expandvars(os.path.expanduser(v))
        elif isinstance(v, dict):
            resolve_config_paths(v)
        elif isinstance(v, list):
            config_dict[k] = [os.path.expandvars(os.path.expanduser(i)) if isinstance(i, str) else i for i in v]

resolve_config_paths(config)

# Concurrency budget: defaults from the available-concurrency config key (100 if unset);
# override per run with --resources concurrency=N (the CLI value wins over config).
workflow.global_resources.setdefault("concurrency", int(config.get("available-concurrency", 100)))

# --- Environments ---
ENV_EMSEQ = config['envs']['emseq']
ENV_METHYLKIT = config['envs']['methylkit']

# --- Repositories ---
R_EMSEQ = config['repos']['emseq']

# --- Data directories ---
D_DATA = config['main-data-dir']
D_EMSEQ = f"{D_DATA}/emseq"
D_REF = f"{D_DATA}/ref"
D_LOGS = f"{D_DATA}/logs"
D_BENCHMARK = f"{D_DATA}/benchmark"
D_INPUTS = f"{D_DATA}/inputs"

# --- Tool parameters ---
MOSDEPTH_QUANT_LEVELS = config.get("mosdepth-quant-levels", "1,5,10,20")
EMSEQ_MINCOV = config.get("emseq-mincov", 2)
FASTP_EXTRA = config.get("fastp", {}).get("extra", "")
EMSEQ_REF_INPUTS = {k: v['input'] for k, v in config['emseq_ref_assemblies'].items()}

# --- Samples and references ---
emseq_library_ids = config["library-ids"]
emseq_ref_names = ["chr22"]
emseq_align_methods = ["bwa_meth", "biscuit"]
spike_builds = ["puc19", "unmeth_lambda"]
spike_host_ref = "chr22"
KEEP_BED = config["keep-bed"]
EXCL_BED = config["exclude-bed"]
meth_map = config["meth-map"]

# --- Sample identity check ---
ENV_EMSEQ_IDENTITY = config['envs']['emseq-identity']
EMSEQ_IDENTITY_SITES = config['emseq-identity']['sites']
EMSEQ_IDENTITY_MIN_DEPTH = config['emseq-identity']['min-depth']
EMSEQ_IDENTITY_K = config['emseq-identity']['k']
EMSEQ_IDENTITY_P = config['emseq-identity']['p']
EMSEQ_IDENTITY_N_MIN = config['emseq-identity']['n-min']
EMSEQ_IDENTITY_SAME_REL = config['emseq-identity']['same-person-relatedness']
EMSEQ_IDENTITY_DIFF_REL = config['emseq-identity']['different-person-relatedness']
EMSEQ_SUBJECT_TSV = config.get('emseq-identity', {}).get('subject-tsv', '')

# --- Rule all ---
rule all:
    input:
        # FASTQs
        expand(
            f"{D_EMSEQ}/fastqs/{{library_id}}.trimmed_{{read}}.fastq.gz",
            library_id=emseq_library_ids,
            read=["R1", "R2"],
        ),
        # Alignment and methylation calling
        expand(
            f"{D_EMSEQ}/dmr/tabix/{{library_id}}.{{emseq_ref_name}}.{{align_method}}.methyldackel.txt.bgz",
            library_id=emseq_library_ids,
            emseq_ref_name=emseq_ref_names,
            align_method=emseq_align_methods,
        ),
        # Spike workflow
        expand(
            f"{D_EMSEQ}/spike/{{library_id}}.{{emseq_ref_name}}.{{align_method}}_methyldackel_CpG.methylKit",
            library_id=emseq_library_ids,
            emseq_ref_name=spike_builds,
            align_method="bwa_meth",
        ),
        # QC - FastQC
        expand(
            f"{D_EMSEQ}/qc/{{library_id}}.{{processing}}_{{read}}_fastqc.zip",
            library_id=emseq_library_ids,
            processing=["raw", "trimmed"],
            read=["R1", "R2"],
        ),
        # QC - mosdepth
        expand(
            f"{D_EMSEQ}/qc/mosdepth_{{library_id}}.{{emseq_ref_name}}.{{align_method}}.mosdepth.summary.txt",
            library_id=emseq_library_ids,
            emseq_ref_name=emseq_ref_names,
            align_method=emseq_align_methods,
        ),
        # QC - M-bias
        expand(
            f"{D_EMSEQ}/qc/{{library_id}}.{{emseq_ref_name}}.{{align_method}}_emseq_mbias.txt",
            library_id=emseq_library_ids,
            emseq_ref_name=emseq_ref_names,
            align_method=emseq_align_methods,
        ),
        # QC - MultiQC (does NOT prompt inputs to run)
        f"{D_EMSEQ}/qc/multiqc.html",
        # Sample identity check
        expand(
            [
                f"{D_EMSEQ}/identity/identity.{{emseq_ref_name}}.library_verdicts.tsv",
                f"{D_EMSEQ}/qc/identity.{{emseq_ref_name}}.multiqc.html",
            ],
            emseq_ref_name=EMSEQ_IDENTITY_SITES,
        ),

# -----------------------------
# Test aliases (duplicate lib003 as lib003b for unique methylKit sample IDs)
# -----------------------------
rule alias_lib003b:
    input:
        r1 = f"{D_INPUTS}/lib003.raw_R1.fastq.gz",
        r2 = f"{D_INPUTS}/lib003.raw_R2.fastq.gz",
    output:
        r1 = f"{D_INPUTS}/lib003b.raw_R1.fastq.gz",
        r2 = f"{D_INPUTS}/lib003b.raw_R2.fastq.gz",
    shell:
        """
        ln -sfr "{input.r1}" "{output.r1}"
        ln -sfr "{input.r2}" "{output.r2}"
        """

# -----------------------------
# Input symlinks
# -----------------------------
rule symlink_input_fastqs:
    message: "Create symlinks for raw input FASTQs into workflow directory"
    input:
        r1 = f"{D_INPUTS}/{{library_id}}.raw_R1.fastq.gz",
        r2 = f"{D_INPUTS}/{{library_id}}.raw_R2.fastq.gz",
    log:
        cmd = f"{D_LOGS}/{{library_id}}_symlink_input_fastqs.log",
    benchmark:
        f"{D_BENCHMARK}/{{library_id}}_symlink_input_fastqs.tsv"
    output:
        r1 = f"{D_EMSEQ}/fastqs/{{library_id}}.raw_R1.fastq.gz",
        r2 = f"{D_EMSEQ}/fastqs/{{library_id}}.raw_R2.fastq.gz",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[symlink-fastqs] $(date) lib={wildcards.library_id}"
        mkdir -p "$(dirname "{output.r1}")"
        ln -sfr "{input.r1}" "{output.r1}"
        ln -sfr "{input.r2}" "{output.r2}"
        """

# -----------------------------
# Include modules
# -----------------------------
include: "emseq.smk"
include: "emseq_identity.smk"
