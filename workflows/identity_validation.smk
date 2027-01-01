# identity_validation.smk: the sample identity module alone, on BAMs made elsewhere
# Tangled from emseq.org; do not edit directly.
#
# The config is given on the command line (--configfile) and stays outside the
# repository with the library table, which holds sample IDs. The table has the
# columns sample_id, subject, batch, bam, and dedup_bam (empty when a library has
# no BAM with X and Y reads); a BAM is a local path or a gs:// path.
import csv
import os

def resolve_config_paths(config_dict):
    for k, v in config_dict.items():
        if isinstance(v, str):
            config_dict[k] = os.path.expandvars(os.path.expanduser(v))
        elif isinstance(v, dict):
            resolve_config_paths(v)
        elif isinstance(v, list):
            config_dict[k] = [os.path.expandvars(os.path.expanduser(i)) if isinstance(i, str) else i for i in v]

resolve_config_paths(config)

workflow.global_resources.setdefault("concurrency", int(config.get("available-concurrency", 100)))

# --- Repositories and data directories ---
R_EMSEQ = config['repos']['emseq']
D_DATA = config['main-data-dir']
D_EMSEQ = f"{D_DATA}/emseq"
D_REF = config['ref-dir']
D_LOGS = f"{D_DATA}/logs"
D_BENCHMARK = f"{D_DATA}/benchmark"

# --- Libraries ---
with open(config["libraries-tsv"], newline="") as handle:
    _rows = list(csv.DictReader(handle, delimiter="\t"))
_bam = {r["sample_id"]: r["bam"] for r in _rows}
_dedup_bam = {r["sample_id"]: r["dedup_bam"] for r in _rows}
emseq_library_ids = [r["sample_id"] for r in _rows if r["batch"] in config["run-batches"]]
_earlier_dir = config.get("earlier-dir", "")

# --- Sample identity check ---
ENV_EMSEQ_IDENTITY = config['envs']['emseq-identity']
EMSEQ_IDENTITY_SITES = config['emseq-identity']['sites']
EMSEQ_IDENTITY_MIN_DEPTH = config['emseq-identity']['min-depth']
EMSEQ_IDENTITY_K = config['emseq-identity']['k']
EMSEQ_IDENTITY_P = config['emseq-identity']['p']
EMSEQ_IDENTITY_N_MIN = config['emseq-identity']['n-min']
EMSEQ_IDENTITY_SAME_REL = config['emseq-identity']['same-person-relatedness']
EMSEQ_IDENTITY_DIFF_REL = config['emseq-identity']['different-person-relatedness']
EMSEQ_SUBJECT_TSV = f"{D_DATA}/subjects.tsv"
# Extracts that an earlier run of this wrapper made for the other batches
EMSEQ_IDENTITY_EARLIER = {
    r["sample_id"]: f"{_earlier_dir}/{r['sample_id']}.{ref}.somalier"
    for r in _rows
    for ref in EMSEQ_IDENTITY_SITES
    if _earlier_dir and r["batch"] in config["earlier-batches"]
}

def EMSEQ_IDENTITY_BAM(library_id):
    return _bam[library_id]

def EMSEQ_IDENTITY_DEDUP_BAM(library_id):
    return _dedup_bam[library_id] or None

rule all:
    input:
        expand(
            [
                f"{D_EMSEQ}/identity/identity.{{emseq_ref_name}}.library_verdicts.tsv",
                f"{D_EMSEQ}/qc/identity.{{emseq_ref_name}}.multiqc.html",
            ],
            emseq_ref_name=EMSEQ_IDENTITY_SITES,
        ),

rule identity_validation_subjects:
    message: "Subject file of the identity module, from the library table"
    input:
        config["libraries-tsv"],
    output:
        EMSEQ_SUBJECT_TSV,
    run:
        with open(output[0], "w") as out:
            print("library_id", "subject", sep="\t", file=out)
            for r in _rows:
                print(r["sample_id"], r["subject"], sep="\t", file=out)

include: "emseq_identity.smk"
