# ============================================================================
# emseq_identity.smk: optional SNP genotype identity check of EM-seq libraries
# Tangled from emseq.org; do not edit directly.
# ============================================================================
# A wrapper opts in by including this file and naming its targets. It adds no
# input to any rule of emseq.smk.
#
# Required wrapper-provided variables (must be in scope before include):
#   R_EMSEQ, D_EMSEQ, D_REF, D_LOGS, D_BENCHMARK: as for emseq.smk
#   emseq_library_ids           : list of library IDs
#   ENV_EMSEQ_IDENTITY          : conda environment YAML path
#   EMSEQ_IDENTITY_SITES        : dict of reference name to Somalier site file
#                                 (path or URL) with that reference's
#                                 chromosome names; human references only
#   EMSEQ_IDENTITY_MIN_DEPTH    : least read depth of a genotyped site
#   EMSEQ_IDENTITY_K            : opposite-homozygous sites that rule out one person
#   EMSEQ_IDENTITY_P            : opposite-homozygous rate of two people
#   EMSEQ_IDENTITY_N_MIN        : fewest shared sites at which a pair is called
#   EMSEQ_IDENTITY_SAME_REL     : least relatedness of a same-person call
#   EMSEQ_IDENTITY_DIFF_REL     : greatest relatedness of a not-same-person call
#   EMSEQ_SUBJECT_TSV           : sample key with the columns library_id,
#                                 subject, and an optional sex; "" for none
# Optional wrapper-provided variables:
#   EMSEQ_IDENTITY_EARLIER      : dict of library ID to the .somalier file of an
#                                 earlier run of the cohort
#   EMSEQ_IDENTITY_BAM          : function of a library ID that returns the BAM to
#                                 genotype, a local path or a gs:// path (default:
#                                 the filtered bwa-meth BAM)
#   EMSEQ_IDENTITY_DEDUP_BAM    : function of a library ID that returns the BAM for
#                                 the X and Y depths, or None to leave the library
#                                 out of them (default: the deduplicated bwa-meth
#                                 BAM)

import os

EMSEQ_IDENTITY_EARLIER = globals().get("EMSEQ_IDENTITY_EARLIER", {})

_repeated = sorted(set(EMSEQ_IDENTITY_EARLIER) & set(emseq_library_ids))
if _repeated:
    raise ValueError(
        f"EMSEQ_IDENTITY_EARLIER names libraries of this run: {', '.join(_repeated)}"
    )


def emseq_identity_repo_file(name):
    """Path of a file of this repository, without the "./" that Snakemake warns of."""
    return os.path.normpath(f"{R_EMSEQ}/{name}")


def emseq_identity_bam(wildcards, name, kind):
    """BAM of one library: the wrapper's function `name` when defined, else the pipeline's."""
    if name in globals():
        return globals()[name](wildcards.library_id)
    return (
        f"{D_EMSEQ}/bams/{wildcards.library_id}.{wildcards.emseq_ref_name}"
        f".bwa_meth.coorsort.{kind}.bam"
    )


def emseq_identity_local(path):
    """The BAM and its index as rule inputs; none for a bucket path, which is a parameter only."""
    return [] if path.startswith("gs://") else [path, f"{path}.bai"]


def emseq_identity_sex_tables(wildcards):
    """X and Y tables of the run's libraries that have a BAM for them."""
    have = globals().get("EMSEQ_IDENTITY_DEDUP_BAM", lambda library_id: True)
    return [
        f"{D_EMSEQ}/identity/{library_id}.{wildcards.emseq_ref_name}.sex.tsv"
        for library_id in emseq_library_ids
        if have(library_id)
    ]

rule emseq_identity_sites:
    message: "Somalier sites that are transversions, which cytosine conversion cannot imitate"
    conda: ENV_EMSEQ_IDENTITY
    input:
        lambda wc: [] if "://" in EMSEQ_IDENTITY_SITES[wc.emseq_ref_name] else EMSEQ_IDENTITY_SITES[wc.emseq_ref_name],
    log:
        cmd = f"{D_LOGS}/{{emseq_ref_name}}_emseq_identity_sites.log",
    params:
        source = lambda wc: EMSEQ_IDENTITY_SITES[wc.emseq_ref_name],
    wildcard_constraints:
        emseq_ref_name = "|".join(EMSEQ_IDENTITY_SITES),
    output:
        vcf = f"{D_REF}/identity/{{emseq_ref_name}}.somalier_sites.transversions.vcf.gz",
        tbi = f"{D_REF}/identity/{{emseq_ref_name}}.somalier_sites.transversions.vcf.gz.tbi",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[identity-sites] $(date) ref={wildcards.emseq_ref_name} source={params.source}"
        mkdir -p "$(dirname "{output.vcf}")"
        source="{params.source}"
        if [[ "$source" == *://* ]]; then
          curl -sSL --fail --retry 5 -o "{output.vcf}.source" "$source"
          source="{output.vcf}.source"
        fi
        # C/T and G/A sites are dropped: conversion reads an unmethylated C as T
        gzip -dc "$source" \
          | awk -F'\\t' '/^#/ {{print; next}} length($4) == 1 && length($5) == 1 && $4 $5 !~ /^(CT|TC|GA|AG)$/' \
          | bgzip > "{output.vcf}"
        rm -f "{output.vcf}.source"
        tabix -f -p vcf "{output.vcf}"
        sites=$(gzip -dc "{output.vcf}" | grep -vc '^#' || true)
        echo "[identity-sites] $sites transversion sites"
        [[ "$sites" -gt 0 ]]
        """

rule emseq_identity_extract:
    message: "Count alleles of one library at the identity sites"
    conda: ENV_EMSEQ_IDENTITY
    input:
        bam   = lambda wc: emseq_identity_local(emseq_identity_bam(wc, "EMSEQ_IDENTITY_BAM", "filt")),
        sites = f"{D_REF}/identity/{{emseq_ref_name}}.somalier_sites.transversions.vcf.gz",
        fasta = f"{D_REF}/bwa_meth/{{emseq_ref_name}}/{{emseq_ref_name}}.fa",
        fai   = f"{D_REF}/bwa_meth/{{emseq_ref_name}}/{{emseq_ref_name}}.fa.fai",
    log:
        cmd = f"{D_LOGS}/{{library_id}}.{{emseq_ref_name}}_emseq_identity_extract.log",
    benchmark:
        f"{D_BENCHMARK}/{{library_id}}.{{emseq_ref_name}}_emseq_identity_extract.tsv"
    params:
        bam = lambda wc: emseq_identity_bam(wc, "EMSEQ_IDENTITY_BAM", "filt"),
    wildcard_constraints:
        emseq_ref_name = "|".join(EMSEQ_IDENTITY_SITES),
    threads: 1
    retries: 2
    output:
        f"{D_EMSEQ}/identity/{{library_id}}.{{emseq_ref_name}}.somalier",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[identity-extract] $(date) lib={wildcards.library_id} ref={wildcards.emseq_ref_name} bam={params.bam}"
        tmp=$(mktemp -d -p "$(dirname "$(realpath -m "{output}")")" extract.XXXXXX)
        trap 'rm -rf "$tmp"' EXIT
        bam="{params.bam}"
        sites=$(realpath "{input.sites}")
        fasta=$(realpath -s "{input.fasta}")
        out=$(realpath -m "{output}")
        if [[ "$bam" == gs://* ]]; then
          export GCS_OAUTH_TOKEN=$(gcloud auth print-access-token)
        else
          bam=$(realpath -s "$bam")
        fi
        # bwa-meth names the read group after the FASTQ files, so the sample name
        # is set here. htslib writes the index of a bucket BAM to the working
        # directory.
        cd "$tmp"
        SOMALIER_SAMPLE_NAME="{wildcards.library_id}" \
          somalier extract -s "$sites" -f "$fasta" -d out "$bam" 2>&1 | tee extract.log
        # a failed read from the bucket is an htslib message, not an exit status
        if grep -q '^\\[E::' extract.log; then exit 1; fi
        mv out/*.somalier "$out"
        """

rule emseq_identity_sex:
    message: "X and Y read depth of one library against its autosomes"
    conda: ENV_EMSEQ_IDENTITY
    input:
        bam    = lambda wc: emseq_identity_local(emseq_identity_bam(wc, "EMSEQ_IDENTITY_DEDUP_BAM", "deduped")),
        script = emseq_identity_repo_file("scripts/emseq_identity_sex.py"),
    log:
        cmd = f"{D_LOGS}/{{library_id}}.{{emseq_ref_name}}_emseq_identity_sex.log",
    params:
        bam = lambda wc: emseq_identity_bam(wc, "EMSEQ_IDENTITY_DEDUP_BAM", "deduped"),
    wildcard_constraints:
        emseq_ref_name = "|".join(EMSEQ_IDENTITY_SITES),
    retries: 2
    output:
        f"{D_EMSEQ}/identity/{{library_id}}.{{emseq_ref_name}}.sex.tsv",
    shell:
        """
        exec 2>> "{log.cmd}"
        echo "[identity-sex] $(date) lib={wildcards.library_id} ref={wildcards.emseq_ref_name} bam={params.bam}" >&2
        bam="{params.bam}"
        script=$(realpath "{input.script}")
        out=$(realpath -m "{output}")
        if [[ "$bam" == gs://* ]]; then
          export GCS_OAUTH_TOKEN=$(gcloud auth print-access-token)
        else
          bam=$(realpath -s "$bam")
        fi
        tmp=$(mktemp -d -p "$(dirname "$(realpath -m "{output}")")" sex.XXXXXX)
        trap 'rm -rf "$tmp"' EXIT
        cd "$tmp"
        samtools idxstats "$bam" > idxstats.txt
        python "$script" "{wildcards.library_id}" < idxstats.txt > "$out"
        """

rule emseq_identity_relate:
    message: "Compare the genotypes of every pair of libraries"
    conda: ENV_EMSEQ_IDENTITY
    input:
        extracts = lambda wc: expand(
            f"{D_EMSEQ}/identity/{{library_id}}.{wc.emseq_ref_name}.somalier",
            library_id=emseq_library_ids,
        ) + list(EMSEQ_IDENTITY_EARLIER.values()),
        sites = f"{D_REF}/identity/{{emseq_ref_name}}.somalier_sites.transversions.vcf.gz",
        key = [EMSEQ_SUBJECT_TSV] if EMSEQ_SUBJECT_TSV else [],
    log:
        cmd = f"{D_LOGS}/{{emseq_ref_name}}_emseq_identity_relate.log",
    benchmark:
        f"{D_BENCHMARK}/{{emseq_ref_name}}_emseq_identity_relate.tsv"
    params:
        min_depth = EMSEQ_IDENTITY_MIN_DEPTH,
        libraries = " ".join([*emseq_library_ids, *EMSEQ_IDENTITY_EARLIER]),
        prefix    = lambda wc, output: output.pairs.removesuffix(".pairs.tsv"),
    wildcard_constraints:
        emseq_ref_name = "|".join(EMSEQ_IDENTITY_SITES),
    output:
        pairs    = f"{D_EMSEQ}/identity/relate.{{emseq_ref_name}}.pairs.tsv",
        samples  = f"{D_EMSEQ}/identity/relate.{{emseq_ref_name}}.samples.tsv",
        html     = f"{D_EMSEQ}/identity/relate.{{emseq_ref_name}}.html",
        expected = f"{D_EMSEQ}/identity/relate.{{emseq_ref_name}}.expected_groups.csv",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[identity-relate] $(date) ref={wildcards.emseq_ref_name} min_depth={params.min_depth}"
        # one line per subject of the key with two or more libraries here
        : > "{output.expected}"
        if [[ -n "{input.key}" ]]; then
          tr ' ' '\\n' <<< "{params.libraries}" \
            | awk -F'\\t' 'FNR == NR {{here[$1]; next}}
                FNR == 1 {{for (i = 1; i <= NF; i++) col[$i] = i; next}}
                $col["library_id"] in here {{
                  s = $col["subject"]; n[s]++; ids[s] = ids[s] (n[s] > 1 ? "," : "") $col["library_id"]}}
                END {{for (s in n) if (n[s] > 1) print ids[s]}}' - <(tr -d '\\r' < "{input.key}") \
            | sort > "{output.expected}"
        fi
        groups=()
        if [[ -s "{output.expected}" ]]; then groups=(-g "{output.expected}"); fi
        # Above 447 libraries Somalier otherwise writes only a random share of
        # the pairs at low relatedness
        export SOMALIER_REPORT_ALL_PAIRS=1
        # the site file changes only the homozygous counts of the sample table
        somalier relate -s "{input.sites}" --min-depth {params.min_depth} ${{groups[@]+"${{groups[@]}}"}} \
          -o "{params.prefix}" {input.extracts}
        """

rule emseq_identity_calls:
    message: "Call every pair and check every library against the sample key"
    conda: ENV_EMSEQ_IDENTITY
    input:
        pairs   = f"{D_EMSEQ}/identity/relate.{{emseq_ref_name}}.pairs.tsv",
        samples = f"{D_EMSEQ}/identity/relate.{{emseq_ref_name}}.samples.tsv",
        sex     = emseq_identity_sex_tables,
        key     = [EMSEQ_SUBJECT_TSV] if EMSEQ_SUBJECT_TSV else [],
        script  = emseq_identity_repo_file("scripts/emseq_identity_calls.py"),
    log:
        cmd = f"{D_LOGS}/{{emseq_ref_name}}_emseq_identity_calls.log",
    params:
        libraries = emseq_library_ids,
        earlier   = list(EMSEQ_IDENTITY_EARLIER),
        key       = f'--key "{EMSEQ_SUBJECT_TSV}"' if EMSEQ_SUBJECT_TSV else "",
        k         = EMSEQ_IDENTITY_K,
        p         = EMSEQ_IDENTITY_P,
        n_min     = EMSEQ_IDENTITY_N_MIN,
        same_rel  = EMSEQ_IDENTITY_SAME_REL,
        diff_rel  = EMSEQ_IDENTITY_DIFF_REL,
    wildcard_constraints:
        emseq_ref_name = "|".join(EMSEQ_IDENTITY_SITES),
    output:
        pairs     = f"{D_EMSEQ}/identity/identity.{{emseq_ref_name}}.pair_calls.tsv",
        flagged   = f"{D_EMSEQ}/identity/identity.{{emseq_ref_name}}.flagged_pairs.tsv",
        verdicts  = f"{D_EMSEQ}/identity/identity.{{emseq_ref_name}}.library_verdicts.tsv",
        libraries = f"{D_EMSEQ}/identity/identity.{{emseq_ref_name}}.libraries.tsv",
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[identity-calls] $(date) ref={wildcards.emseq_ref_name}"
        python "{input.script}" \
          "{input.pairs}" "{input.samples}" \
          "{output.pairs}" "{output.flagged}" "{output.verdicts}" "{output.libraries}" \
          --libraries {params.libraries} \
          --earlier {params.earlier} \
          --sex {input.sex} \
          {params.key} \
          --k {params.k} --p {params.p} --n-min {params.n_min} \
          --same-relatedness {params.same_rel} --different-relatedness {params.diff_rel}
        """

rule emseq_identity_multiqc:
    message: "MultiQC report of the Somalier relatedness tables, apart from the pipeline's report"
    conda: ENV_EMSEQ_IDENTITY
    input:
        pairs   = f"{D_EMSEQ}/identity/relate.{{emseq_ref_name}}.pairs.tsv",
        samples = f"{D_EMSEQ}/identity/relate.{{emseq_ref_name}}.samples.tsv",
        config  = emseq_identity_repo_file("config/emseq-identity-multiqc.yaml"),
    log:
        cmd = f"{D_LOGS}/{{emseq_ref_name}}_emseq_identity_multiqc.log",
    wildcard_constraints:
        emseq_ref_name = "|".join(EMSEQ_IDENTITY_SITES),
    output:
        html = f"{D_EMSEQ}/qc/identity.{{emseq_ref_name}}.multiqc.html",
        data = directory(f"{D_EMSEQ}/qc/identity.{{emseq_ref_name}}.multiqc_data"),
    shell:
        """
        exec &>> "{log.cmd}"
        echo "[identity-multiqc] $(date) ref={wildcards.emseq_ref_name}"
        multiqc "{input.pairs}" "{input.samples}" \
          --force --config "{input.config}" \
          --outdir "$(dirname "{output.html}")" \
          --filename "$(basename "{output.html}")"
        """
