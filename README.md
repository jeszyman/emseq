The EM-seq repository provides two modular Snakemake workflows for enzymatic methylation sequencing data, and an optional module that checks sample identity. All are designed to be included from a project-specific wrapper Snakefile that defines samples, references, and resource limits.  


# Table of Contents

-   [Configuration](#configuration)
    -   [YAML config file](#yaml-config-file)
    -   [Wrapper Snakefile](#wrapper-snakefile)
    -   [Resource management](#resource-management)
    -   [Reference assemblies](#reference-assemblies)
    -   [Experiments (differential methylation)](#experiments-differential-methylation)
    -   [Conda environments](#conda-environments)
    -   [Analysis module setup](#analysis-module-setup)
-   [`emseq.smk` — Core Processing](#emseqsmk--core-processing)
    -   [Wrapper variables](#wrapper-variables)
    -   [Processing steps](#processing-steps)
    -   [Outputs](#outputs)
-   [`emseq_analysis.smk` — Downstream Analysis](#emseq_analysissmk--downstream-analysis)
    -   [Wrapper variables](#wrapper-variables-1)
    -   [Processing steps](#processing-steps-1)
    -   [Outputs](#outputs-1)
-   [`emseq_identity.smk`: Sample Identity Check (optional)](#emseq_identitysmk-sample-identity-check-optional)
    -   [Wrapper variables](#wrapper-variables-2)
    -   [Outputs](#outputs-2)
-   [Testing](#testing)
    -   [Test wrappers](#test-wrappers)
    -   [Test data limitations](#test-data-limitations)
-   [Continuous Integration](#continuous-integration)
-   [Change Log](#change-log)


<a id="configuration"></a>

# Configuration

Configuration is split between a YAML config file and a wrapper Snakefile. The YAML holds all declarative settings: sample lists, reference genome definitions, tool parameters, environment paths, and resource limits. The wrapper Snakefile reads the YAML and assigns every variable that the modules consume — environments, directories, sample lists, tool parameters, and project-level decisions like which references to align against and which spike-ins were included. The wrapper also defines the `rule all` output targets and any project-specific custom rules (e.g. input symlinks, sample aliases).  

This separation serves two purposes. First, the YAML is portable across machines and projects while the wrapper encodes the specific run configuration. Second, when a project composes multiple pipeline modules (e.g. EM-seq + cfDNA CNA + fragmentation analysis), the wrapper is the single place where all variable names from all modules are visible. This makes namespace collisions immediately obvious rather than hidden inside separate module files.  


<a id="yaml-config-file"></a>

## YAML config file

Passed via `--configfile`. See `config/test.yaml` for a complete working example.  

Core keys:  

<table border="2" cellspacing="0" cellpadding="6" rules="groups" frame="hsides">


<colgroup>
<col  class="org-left" />

<col  class="org-left" />
</colgroup>
<tbody>
<tr>
<td class="org-left"><code>main-data-dir</code></td>
<td class="org-left">Root data directory; all subdirectories derived from this</td>
</tr>

<tr>
<td class="org-left"><code>library-ids</code></td>
<td class="org-left">List of sample IDs to process</td>
</tr>

<tr>
<td class="org-left"><code>keep-bed</code></td>
<td class="org-left">BED of regions to retain after filtering</td>
</tr>

<tr>
<td class="org-left"><code>exclude-bed</code></td>
<td class="org-left">BED of blacklist regions to exclude</td>
</tr>

<tr>
<td class="org-left"><code>emseq_ref_assemblies</code></td>
<td class="org-left">Nested map of reference genomes (see below)</td>
</tr>

<tr>
<td class="org-left"><code>meth-map</code></td>
<td class="org-left">Experiment definitions for differential methylation (see below)</td>
</tr>

<tr>
<td class="org-left"><code>envs</code></td>
<td class="org-left">Paths to conda environment YAMLs (<code>emseq</code>, <code>methylkit</code>, <code>haplotype</code>, <code>deconv</code>)</td>
</tr>

<tr>
<td class="org-left"><code>repos</code></td>
<td class="org-left">Paths to this repo and external tool repos</td>
</tr>

<tr>
<td class="org-left"><code>mosdepth-quant-levels</code></td>
<td class="org-left">Coverage quantization thresholds (default: <code>1,5,10,20</code>)</td>
</tr>

<tr>
<td class="org-left"><code>emseq-mincov</code></td>
<td class="org-left">Minimum coverage for methylKit (default: <code>2</code>)</td>
</tr>

<tr>
<td class="org-left"><code>fastp.extra</code></td>
<td class="org-left">Additional fastp arguments (default: none)</td>
</tr>
</tbody>
</table>

Analysis-specific keys (required only for `emseq_analysis.smk`; see Analysis module setup below for how to prepare these):  

<table border="2" cellspacing="0" cellpadding="6" rules="groups" frame="hsides">


<colgroup>
<col  class="org-left" />

<col  class="org-left" />
</colgroup>
<tbody>
<tr>
<td class="org-left"><code>repos.mhaptools</code></td>
<td class="org-left">Path to cloned mHapTools repo (with compiled binary)</td>
</tr>

<tr>
<td class="org-left"><code>repos.wgbs_tools</code></td>
<td class="org-left">Path to cloned wgbs_tools repo (with built C extensions)</td>
</tr>

<tr>
<td class="org-left"><code>repos.uxm_deconv</code></td>
<td class="org-left">Path to cloned UXM_deconv repo</td>
</tr>

<tr>
<td class="org-left"><code>haplotype.cpg-ref</code></td>
<td class="org-left">Tabixed CpG reference (generated from reference FASTA)</td>
</tr>

<tr>
<td class="org-left"><code>haplotype.mhb-bed</code></td>
<td class="org-left">Methylation haplotype block BED (Guo 2017 liftover to hg38)</td>
</tr>

<tr>
<td class="org-left"><code>haplotype.metrics</code></td>
<td class="org-left">List of haplotype metrics to compute (e.g. <code>[MHL, PDR, Entropy]</code>)</td>
</tr>

<tr>
<td class="org-left"><code>deconv.genome-name</code></td>
<td class="org-left">wgbs_tools genome identifier</td>
</tr>

<tr>
<td class="org-left"><code>deconv.atlas</code></td>
<td class="org-left">UXM deconvolution atlas TSV (from UXM_deconv repo)</td>
</tr>
</tbody>
</table>


<a id="wrapper-snakefile"></a>

## Wrapper Snakefile

The wrapper reads the YAML config and assigns every variable that the included modules expect. This is deliberate: by centralizing all variable assignments in one file, you can see at a glance every name in scope across all modules and catch collisions before they become runtime bugs. The wrapper also makes project-level decisions that do not belong in the YAML — which reference genomes to align against and which spike-in controls were included — and defines the `rule all` output targets.  

A minimal wrapper follows this structure:  

    import os
    configfile: "config/my_project.yaml"
    
    def resolve_config_paths(config_dict):
        for k, v in config_dict.items():
            if isinstance(v, str):
                config_dict[k] = os.path.expandvars(os.path.expanduser(v))
            elif isinstance(v, dict):
                resolve_config_paths(v)
            elif isinstance(v, list):
                config_dict[k] = [os.path.expandvars(os.path.expanduser(i))
                                  if isinstance(i, str) else i for i in v]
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
    emseq_ref_names = ["ncbi_decoy_hg38"]   # project decision
    emseq_align_methods = ["bwa_meth"]       # project decision
    spike_builds = ["puc19", "unmeth_lambda"]  # project decision
    spike_host_ref = "ncbi_decoy_hg38"         # project decision
    KEEP_BED = config["keep-bed"]
    EXCL_BED = config["exclude-bed"]
    meth_map = config["meth-map"]
    
    rule all:
        input:
            expand(f"{D_EMSEQ}/dmr/tabix/{{lib}}.{{ref}}.bwa_meth.methyldackel.txt.bgz",
                   lib=emseq_library_ids, ref=emseq_ref_names),
            # ... additional targets
    
    include: "emseq.smk"
    include: "emseq_analysis.smk"   # optional

The test wrappers (`workflows/test.smk`, `workflows/test-analysis.smk`) and `config/example-config.yaml` serve as templates for creating project-specific wrappers.  


<a id="resource-management"></a>

## Resource management

Resource management uses two mechanisms: **threads** and **concurrency**.  

**Threads** is a built-in Snakemake feature. Some rules use `threads: workflow.cores` to consume all available cores (e.g. alignment), while others use a hardcoded thread count for I/O-bound operations where more cores don't help (e.g. `threads: 8` for samtools sort, dedup, BAM filtering). Rules that use `workflow.cores` are automatically capped at the `--cores` flag value, so the same workflow runs correctly on any machine.  

**Concurrency** is a custom resource pattern using Snakemake's `resources:` directive. Each rule declares a concurrency *cost*, and a global *budget* defaults from the `available-concurrency` config key (100 if unset) — the wrapper applies it via `workflow.global_resources.setdefault("concurrency", ...)` — and can be overridden per run with `--resources concurrency=N` (the CLI value wins). Snakemake schedules jobs as long as the total concurrency cost of running jobs stays within the budget. The system is calibrated so that a rule with `concurrency = 100` runs one at a time when `--resources concurrency=100`. On a larger machine, setting `--resources concurrency=300` allows three such jobs in parallel. Lighter-weight rules declare lower costs — for example, a rule with `concurrency = 10` allows 10 simultaneous instances at `--resources concurrency=100`, or 30 at `--resources concurrency=300`. This ratio-based approach means the same rule definitions work across machines of different sizes; only the global budget changes.  

Not every rule needs concurrency. Rules that are I/O-bound and individually lightweight (BAM filtering, samtools stats, M-bias, spike-in methylation calling) have no concurrency declaration — Snakemake schedules them freely based on available cores. Concurrency is reserved for rules that are either resource-intensive (alignment: `concurrency = 100`), memory-constrained (methylKit R jobs: `concurrency = 50`), or benefit from controlled parallelism (methylation calling, dedup: `concurrency = 25`).  

The budget defaults to `available-concurrency` in the config, so a normal run only needs `--cores`. Pass `--resources concurrency=N` to override the config default (e.g. to run more jobs in parallel on a large machine):  

    # Default: budget from config (available-concurrency: 100)
    snakemake -s workflows/test.smk --cores 8
    
    # Large workstation: same config budget, more cores
    snakemake -s workflows/test.smk --cores 48
    
    # Very large machine: override the budget to run more jobs in parallel
    snakemake -s workflows/test.smk --cores 96 --resources concurrency=300


<a id="reference-assemblies"></a>

## Reference assemblies

Reference genomes are specified as a nested map in `emseq_ref_assemblies`. Each entry includes a download URL, short name, and the expected input filename. The core module handles indexing automatically. This map should include both the primary alignment reference and the spike-in control references used for conversion rate estimation.  

    emseq_ref_assemblies:
      # Primary alignment reference
      ncbi_decoy_hg38:
        url: https://ftp.ncbi.nlm.nih.gov/...
        name: ncbi_decoy_hg38
        input: GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna.gz
      # Spike-in controls (EM-seq kit includes these for conversion rate QC)
      unmeth_lambda:
        url: https://www.neb.com/...
        name: unmeth_lambda
        input: lambda.fa.gz
      puc19:
        url: https://www.neb.com/...
        name: puc19
        input: pUC19.fa.gz


<a id="experiments-differential-methylation"></a>

## Experiments (differential methylation)

The `meth-map` config key defines one or more differential methylation experiments. Each experiment specifies the samples, reference, aligner, treatment vector, and methylKit parameters.  

    meth-map:
      tumor_vs_normal:
        libs: ["sample_A", "sample_B", "sample_C", "sample_D"]
        emseq_ref_name: ["ncbi_decoy_hg38"]
        align_method: ["bwa_meth"]
        tx: [1, 1, 0, 0]
        mincov: 10
        mingroup: 1
        chunksize: "1e9"
        win_size: 10000


<a id="conda-environments"></a>

## Conda environments

Five conda environment YAMLs are provided in `config/`. Wrappers reference them by relative path. When running with `--use-conda`, Snakemake creates isolated prefix-based environments from these files.  

<table border="2" cellspacing="0" cellpadding="6" rules="groups" frame="hsides">


<colgroup>
<col  class="org-left" />

<col  class="org-left" />
</colgroup>
<tbody>
<tr>
<td class="org-left"><code>emseq-conda-env.yaml</code></td>
<td class="org-left">Core tools: samtools, mosdepth, R packages</td>
</tr>

<tr>
<td class="org-left"><code>methylkit-conda-env.yaml</code></td>
<td class="org-left">R/methylKit, annotatr, GenomicRanges</td>
</tr>

<tr>
<td class="org-left"><code>haplotype-conda-env.yaml</code></td>
<td class="org-left">mhaptk (Java), htslib, pytabix</td>
</tr>

<tr>
<td class="org-left"><code>deconv-conda-env.yaml</code></td>
<td class="org-left">wgbs_tools and UXM dependencies</td>
</tr>

<tr>
<td class="org-left"><code>emseq-identity-conda-env.yaml</code></td>
<td class="org-left">Somalier, samtools, pandas, MultiQC</td>
</tr>
</tbody>
</table>


<a id="analysis-module-setup"></a>

## Analysis module setup

The core pipeline (`emseq.smk`) has no external prerequisites — all tools are installed via conda and reference indexing is automated.  

The analysis pipeline (`emseq_analysis.smk`) requires external tool repositories and reference files that must be prepared once before running. These are one-time setup steps that depend on the genome build. The results feed into the analysis-specific YAML config keys listed above.  

-   External tool repositories → `repos.*` config keys

    Clone the three external repos:  
    
        ./tools/setup_repos.sh
    
    Then build each tool:  
    
        # mHapTools — ships macOS binary; must be compiled from source on Linux
        cd ~/repos/mHapTools
        cd htslib && ./configure && make -j4 && cd ..
        sed -i 's/libhts.dylib/libhts.so/' CMakeLists.txt
        cmake -B build -DCMAKE_BUILD_TYPE=Release
        cmake --build build -j4
        cp build/mhaptools .
        
        # wgbs_tools — C extensions must be built inside the deconv conda env
        cd ~/repos/wgbs_tools
        /path/to/deconv-conda-prefix/bin/python setup.py
        
        # UXM_deconv — pure Python, no build needed
    
    Set the `repos` config keys to the resulting paths:  
    
        repos:
          mhaptools: ~/repos/mHapTools
          wgbs_tools: ~/repos/wgbs_tools
          uxm_deconv: ~/repos/UXM_deconv

-   Analysis reference files → `haplotype.*` and `deconv.*` config keys

    Three reference files are needed. Detailed preparation steps are documented in emseq.org under `** Reference preparation`.  
    
    **CpG reference** → `haplotype.cpg-ref` — a tabixed file of all CpG dinucleotide positions in the reference genome. Generate from the reference FASTA:  
    
        awk 'BEGIN{OFS="\t"} /^>/{chr=substr($1,2);pos=0;prev="";next}
          {seq=toupper($0); if(prev=="C" && substr(seq,1,1)=="G") print chr,pos-1,pos;
          for(i=1;i<length(seq);i++)
            if(substr(seq,i,2)=="CG") print chr,pos+i-1,pos+i;
          pos+=length(seq); prev=substr(seq,length(seq),1)}' ref.fa | bgzip > hg38_CpG.gz
        tabix -b 2 -e 3 hg38_CpG.gz
    
    **MHB reference** → `haplotype.mhb-bed` — methylation haplotype blocks from Guo et al. 2017 Nature Genetics. The published coordinates are hg19; liftOver to hg38:  
    
        # 1. Download Supplementary Table 1 from Guo 2017 (Excel)
        # 2. Extract chr/start/end to BED (see emseq.org Reference preparation)
        # 3. liftOver hg19 → hg38
        liftOver guo2017_mhb_hg19.bed hg19ToHg38.over.chain.gz guo2017_mhb_hg38.bed unmapped.bed
        sort -k1,1 -k2,2n guo2017_mhb_hg38.bed > guo2017_mhb_hg38_sorted.bed
    
    **UXM atlas** → `deconv.atlas` — available in the cloned UXM\_deconv repo:  
    
        # Use the atlas matching your genome build:
        ~/repos/UXM_deconv/supplemental/Atlas.U25.l4.hg38.tsv


<a id="emseqsmk--core-processing"></a>

# `emseq.smk` — Core Processing

Paired-end FASTQ files in, per-sample CpG methylation calls and QC metrics out.  


<a id="wrapper-variables"></a>

## Wrapper variables

The wrapper assigns all variables before `include: "emseq.smk"` (see the Wrapper Snakefile section for the full pattern):  

<table border="2" cellspacing="0" cellpadding="6" rules="groups" frame="hsides">


<colgroup>
<col  class="org-left" />

<col  class="org-left" />
</colgroup>
<tbody>
<tr>
<td class="org-left"><code>ENV_EMSEQ</code>, <code>ENV_METHYLKIT</code></td>
<td class="org-left">Conda environment YAML paths</td>
</tr>

<tr>
<td class="org-left"><code>R_EMSEQ</code></td>
<td class="org-left">Repository root path</td>
</tr>

<tr>
<td class="org-left"><code>D_DATA</code>, <code>D_EMSEQ</code>, <code>D_REF</code>, <code>D_LOGS</code>, <code>D_BENCHMARK</code>, <code>D_INPUTS</code></td>
<td class="org-left">Directory layout (derived from <code>main-data-dir</code>)</td>
</tr>

<tr>
<td class="org-left"><code>emseq_library_ids</code></td>
<td class="org-left">List of sample IDs (from config)</td>
</tr>

<tr>
<td class="org-left"><code>emseq_ref_names</code></td>
<td class="org-left">Reference genome names to align against (project decision)</td>
</tr>

<tr>
<td class="org-left"><code>emseq_align_methods</code></td>
<td class="org-left">Alignment methods to run (e.g. <code>["bwa_meth"]</code> or <code>["bwa_meth","biscuit"]</code>)</td>
</tr>

<tr>
<td class="org-left"><code>spike_builds</code></td>
<td class="org-left">Spike-in reference names included in this run (project decision)</td>
</tr>

<tr>
<td class="org-left"><code>spike_host_ref</code></td>
<td class="org-left">Sample reference the controls are aligned together with (project decision)</td>
</tr>

<tr>
<td class="org-left"><code>EMSEQ_REF_INPUTS</code></td>
<td class="org-left">Dict mapping ref name → input FASTA filename</td>
</tr>

<tr>
<td class="org-left"><code>KEEP_BED</code>, <code>EXCL_BED</code></td>
<td class="org-left">Region filter BED file paths</td>
</tr>

<tr>
<td class="org-left"><code>meth_map</code></td>
<td class="org-left">Experiment map for differential methylation</td>
</tr>

<tr>
<td class="org-left"><code>MOSDEPTH_QUANT_LEVELS</code></td>
<td class="org-left">Coverage quantization thresholds (default: <code>1,5,10,20</code>)</td>
</tr>

<tr>
<td class="org-left"><code>EMSEQ_MINCOV</code></td>
<td class="org-left">Minimum coverage for methylKit (default: <code>2</code>)</td>
</tr>

<tr>
<td class="org-left"><code>FASTP_EXTRA</code></td>
<td class="org-left">Additional fastp arguments (default: none)</td>
</tr>
</tbody>
</table>


<a id="processing-steps"></a>

## Processing steps

-   **Trimming and QC**: Adapter removal and quality trimming (fastp), read quality assessment before and after trimming (FastQC)
-   **Alignment**: Bisulfite-aware alignment to one or more reference genomes via BWA-meth and/or Biscuit, coordinate sorting
-   **Duplicate handling**: Duplicate marking with dupsifter, then BAM filtering that removes marked duplicates along with secondary, supplementary, and failed QC reads
-   **Methylation calling**: CpG methylation extraction in methylKit format (MethylDackel), per-sample methylKit object creation, tabix indexing
-   **Coverage**: Depth profiling with threshold summaries and quantization tracks (mosdepth), aggregated coverage plots
-   **Spike-in controls**: Alignment to pUC19 (methylated) and Lambda (unmethylated) spike-in references for conversion rate estimation
-   **Bias detection**: Position-dependent methylation bias assessment (MethylDackel mbias)
-   **Reporting**: Aggregated QC report (MultiQC)

**Design decision — duplicate marking vs. removal:** Deduplication is deliberately split into two rules. `emseq_dedup` uses dupsifter to **mark** duplicates (SAM flag 0x400) without removing them. `emseq_filter_bam` then **removes** marked duplicates as part of a combined filter (`-F 3852`: secondary + supplementary + failed QC + duplicates, and both mates mapped) while also requiring inward-facing pairs on one chromosome with a fragment of at most 1,000 bp (`EMSEQ_PAIR_FILTER`), MAPQ ≥ 30, and intersection with keep/exclude BED regions. Separating these steps ensures that the marked-but-unfiltered BAM is available for M-bias assessment, where the full read set is needed to accurately detect position-dependent biases before duplicate removal.  

![img](resources/test_smk.png)  


<a id="outputs"></a>

## Outputs

<table border="2" cellspacing="0" cellpadding="6" rules="groups" frame="hsides">


<colgroup>
<col  class="org-left" />

<col  class="org-left" />
</colgroup>
<tbody>
<tr>
<td class="org-left"><code>emseq/fastqs/{lib}.trimmed_{R1,R2}.fastq.gz</code></td>
<td class="org-left">Adapter-trimmed paired-end reads</td>
</tr>

<tr>
<td class="org-left"><code>emseq/bams/{lib}.{ref}.{aligner}.coorsort.deduped.bam</code></td>
<td class="org-left">Coordinate-sorted BAM with duplicates marked (not removed)</td>
</tr>

<tr>
<td class="org-left"><code>emseq/bams/{lib}.{ref}.{aligner}.coorsort.filt.bam</code></td>
<td class="org-left">Final filtered BAM: duplicates removed, MAPQ ≥ 30, inward pairs ≤ 1,000 bp, on-target</td>
</tr>

<tr>
<td class="org-left"><code>emseq/dmr/tabix/{lib}.{ref}.{aligner}.methyldackel.txt.bgz</code></td>
<td class="org-left">Per-CpG methylation calls, tabix-indexed</td>
</tr>

<tr>
<td class="org-left"><code>emseq/meth/{lib}.{ref}.{aligner}_methyldackel_CpG.methylKit</code></td>
<td class="org-left">Per-sample methylKit object</td>
</tr>

<tr>
<td class="org-left"><code>emseq/spike/{lib}.{spike}.{aligner}_methyldackel_CpG.methylKit</code></td>
<td class="org-left">Spike-in methylation calls for conversion rate estimation</td>
</tr>

<tr>
<td class="org-left"><code>emseq/qc/{lib}.{raw,trimmed}_{R1,R2}_fastqc.{html,zip}</code></td>
<td class="org-left">Per-sample FastQC reports (pre- and post-trimming)</td>
</tr>

<tr>
<td class="org-left"><code>emseq/qc/{lib}.{ref}.{aligner}_emseq_mbias.txt</code></td>
<td class="org-left">M-bias profile for position-dependent bias detection</td>
</tr>

<tr>
<td class="org-left"><code>emseq/qc/mosdepth_{lib}.{ref}.{aligner}.mosdepth.summary.txt</code></td>
<td class="org-left">Coverage depth summary with threshold and quantization tracks</td>
</tr>

<tr>
<td class="org-left"><code>emseq/qc/{lib}_emseq_fastp.{html,json}</code></td>
<td class="org-left">Fastp trimming report</td>
</tr>

<tr>
<td class="org-left"><code>emseq/qc/multiqc.html</code></td>
<td class="org-left">Aggregated QC report across all samples</td>
</tr>

<tr>
<td class="org-left"><code>emseq/identity/identity.{ref}.library_verdicts.tsv</code></td>
<td class="org-left">Verdict of each library against the sample key, with the reason</td>
</tr>

<tr>
<td class="org-left"><code>emseq/identity/identity.{ref}.flagged_pairs.tsv</code></td>
<td class="org-left">Pairs of libraries that disagree with the sample key</td>
</tr>
</tbody>
</table>


<a id="emseq_analysissmk--downstream-analysis"></a>

# `emseq_analysis.smk` — Downstream Analysis

Filtered BAMs and methylation calls in, differential methylation results, haplotype metrics, and tissue deconvolution out.  


<a id="wrapper-variables-1"></a>

## Wrapper variables

All core variables (above), plus these analysis-specific variables assigned in the wrapper:  

<table border="2" cellspacing="0" cellpadding="6" rules="groups" frame="hsides">


<colgroup>
<col  class="org-left" />

<col  class="org-left" />
</colgroup>
<tbody>
<tr>
<td class="org-left"><code>ENV_HAPLOTYPE</code>, <code>ENV_DECONV</code></td>
<td class="org-left">Conda environment YAML paths for haplotype and deconvolution</td>
</tr>

<tr>
<td class="org-left"><code>R_MHAPTOOLS</code>, <code>R_WGBSTOOLS</code>, <code>R_UXM</code></td>
<td class="org-left">Paths to cloned external tool repositories</td>
</tr>

<tr>
<td class="org-left"><code>CPG_REF</code></td>
<td class="org-left">Tabixed CpG reference file (hg38)</td>
</tr>

<tr>
<td class="org-left"><code>MHB_BED</code></td>
<td class="org-left">Methylation haplotype block BED (e.g. Guo 2017 liftover)</td>
</tr>

<tr>
<td class="org-left"><code>HAP_METRICS</code></td>
<td class="org-left">Space-separated haplotype metric names</td>
</tr>

<tr>
<td class="org-left"><code>DECONV_GENOME</code></td>
<td class="org-left">wgbs_tools genome identifier</td>
</tr>

<tr>
<td class="org-left"><code>DECONV_ATLAS</code></td>
<td class="org-left">UXM deconvolution reference atlas TSV</td>
</tr>
</tbody>
</table>

External tool repositories must be cloned before running (see `tools/setup_repos.sh`).  


<a id="processing-steps-1"></a>

## Processing steps

-   **Differential methylation**: Per-sample methylKit unite across an experiment, differential methylation calling at both per-base and tiled (windowed) resolution, extraction of positional methylation values for significant sites (methylKit)
-   **CpG annotation**: Genomic feature annotation of differentially methylated regions — CpG islands, shores, shelves, inter-CGI regions, gene promoters, exons, introns (annotatr)
-   **Methylation haplotypes**: BAM-to-mhap format conversion (mHapTools), per-MHB haplotype metrics including MHL, PDR, and entropy (mhaptk)
-   **Tissue deconvolution**: Chromosome-prefix BAM reheading, pat/beta file generation (wgbs\_tools), cell-type-of-origin deconvolution against a reference atlas (UXM)

![img](resources/test_analysis_smk.png)  


<a id="outputs-1"></a>

## Outputs

<table border="2" cellspacing="0" cellpadding="6" rules="groups" frame="hsides">


<colgroup>
<col  class="org-left" />

<col  class="org-left" />
</colgroup>
<tbody>
<tr>
<td class="org-left"><code>emseq/dmr/diff/methylBase_{experiment}.txt.bgz</code></td>
<td class="org-left">United methylation data across samples, tabix-indexed</td>
</tr>

<tr>
<td class="org-left"><code>emseq/dmr/diff/methylDiff_{experiment}.txt.bgz</code></td>
<td class="org-left">Differentially methylated CpGs (per-base), tabix-indexed</td>
</tr>

<tr>
<td class="org-left"><code>emseq/dmr/diff/methylBase_{experiment}.tiled.txt.bgz</code></td>
<td class="org-left">Tiled (windowed) united methylation data</td>
</tr>

<tr>
<td class="org-left"><code>emseq/dmr/diff/{experiment}_pos_meth.tsv</code></td>
<td class="org-left">Positional methylation values for significant sites</td>
</tr>

<tr>
<td class="org-left"><code>emseq/dmr/annotation/{experiment}_annotated.tsv</code></td>
<td class="org-left">DMRs annotated with genomic features (CpG islands, promoters, etc.)</td>
</tr>

<tr>
<td class="org-left"><code>emseq/haplotype/{lib}.{ref}.{aligner}.mhap.gz</code></td>
<td class="org-left">Methylation haplotype calls per read (mhap format), tabix-indexed</td>
</tr>

<tr>
<td class="org-left"><code>emseq/haplotype/{lib}.{ref}.{aligner}_mhl.txt</code></td>
<td class="org-left">Per-MHB haplotype metrics (MHL, PDR, entropy)</td>
</tr>

<tr>
<td class="org-left"><code>emseq/deconv/{lib}.{ref}.{aligner}.chr.pat.gz</code></td>
<td class="org-left">Per-read methylation patterns for deconvolution (wgbs_tools pat format)</td>
</tr>

<tr>
<td class="org-left"><code>emseq/deconv/{lib}.{ref}.{aligner}.chr.beta</code></td>
<td class="org-left">Per-CpG average methylation (wgbs_tools beta format)</td>
</tr>

<tr>
<td class="org-left"><code>emseq/deconv/uxm_results.csv</code></td>
<td class="org-left">Cell-type-of-origin deconvolution fractions across all samples</td>
</tr>
</tbody>
</table>


<a id="emseq_identitysmk-sample-identity-check-optional"></a>

# `emseq_identity.smk`: Sample Identity Check (optional)

Filtered BAMs and a sample key in, pairs and libraries that disagree with the key out. The method, its numbers, and its limits are in [METHOD.md](METHOD.md), Sample identity check.  


<a id="wrapper-variables-2"></a>

## Wrapper variables

The wrapper assigns these, in addition to the core variables, before `include: "emseq_identity.smk"`, and adds the outputs it wants to `rule all`. `workflows/test.smk` is a working example, and `config/test.yaml` holds the measured values.  

<table border="2" cellspacing="0" cellpadding="6" rules="groups" frame="hsides">


<colgroup>
<col  class="org-left" />

<col  class="org-left" />
</colgroup>
<tbody>
<tr>
<td class="org-left"><code>ENV_EMSEQ_IDENTITY</code></td>
<td class="org-left">Conda environment YAML path</td>
</tr>

<tr>
<td class="org-left"><code>EMSEQ_IDENTITY_SITES</code></td>
<td class="org-left">Dict mapping each human reference to a Somalier site file (path or URL) with its chromosome names</td>
</tr>

<tr>
<td class="org-left"><code>EMSEQ_IDENTITY_MIN_DEPTH</code></td>
<td class="org-left">Least read depth of a genotyped site (measured at 7)</td>
</tr>

<tr>
<td class="org-left"><code>EMSEQ_IDENTITY_K</code>, <code>EMSEQ_IDENTITY_P</code>, <code>EMSEQ_IDENTITY_N_MIN</code></td>
<td class="org-left">k, p, and the fixed floor of N (1, 0.0587, 31)</td>
</tr>

<tr>
<td class="org-left"><code>EMSEQ_IDENTITY_SAME_REL</code>, <code>EMSEQ_IDENTITY_DIFF_REL</code></td>
<td class="org-left">Relatedness limits of the two calls (0.8, 0.3)</td>
</tr>

<tr>
<td class="org-left"><code>EMSEQ_SUBJECT_TSV</code></td>
<td class="org-left">Sample key with the columns <code>library_id</code>, <code>subject</code>, and an optional <code>sex</code>; an empty string for none</td>
</tr>

<tr>
<td class="org-left"><code>EMSEQ_IDENTITY_EARLIER</code></td>
<td class="org-left">Optional. Dict mapping the libraries of earlier runs to their <code>.somalier</code> files</td>
</tr>

<tr>
<td class="org-left"><code>EMSEQ_IDENTITY_BAM</code>, <code>EMSEQ_IDENTITY_DEDUP_BAM</code></td>
<td class="org-left">Optional. Functions from a library ID to a BAM, local or <code>gs://</code>, in place of the pipeline's own</td>
</tr>
</tbody>
</table>


<a id="outputs-2"></a>

## Outputs

<table border="2" cellspacing="0" cellpadding="6" rules="groups" frame="hsides">


<colgroup>
<col  class="org-left" />

<col  class="org-left" />
</colgroup>
<tbody>
<tr>
<td class="org-left"><code>emseq/identity/identity.{ref}.library_verdicts.tsv</code></td>
<td class="org-left">One verdict per library (contradicted, confirmed, unconfirmed, not in key) with its reason</td>
</tr>

<tr>
<td class="org-left"><code>emseq/identity/identity.{ref}.flagged_pairs.tsv</code></td>
<td class="org-left">Pairs whose call disagrees with the sample key</td>
</tr>

<tr>
<td class="org-left"><code>emseq/identity/identity.{ref}.pair_calls.tsv</code></td>
<td class="org-left">Relatedness, opposite-homozygous sites, shared sites, and call of every pair</td>
</tr>

<tr>
<td class="org-left"><code>emseq/identity/identity.{ref}.libraries.tsv</code></td>
<td class="org-left">Genotyped sites, their depth, and X and Y depth ratios beside the key's sex</td>
</tr>

<tr>
<td class="org-left"><code>emseq/identity/{lib}.{ref}.somalier</code></td>
<td class="org-left">Allele counts of one library, which a later run can read as an earlier extract</td>
</tr>

<tr>
<td class="org-left"><code>emseq/qc/identity.{ref}.multiqc.html</code></td>
<td class="org-left">MultiQC report of Somalier's relatedness tables</td>
</tr>
</tbody>
</table>


<a id="testing"></a>

# Testing

The repository includes in-repo test data and wrapper Snakefiles for both modules. Test data consists of real EM-seq reads subsetted to chr22 with matching spike-in references (pUC19, Lambda), blacklist regions, and analysis references (CpG sites, MHB blocks).  


<a id="test-wrappers"></a>

## Test wrappers

-   `workflows/test.smk` — tests the core module (`emseq.smk`) end-to-end: FASTQ → trimming → alignment (BWA-meth + Biscuit) → dedup → filter → methylation calling → QC
-   `workflows/test-analysis.smk` — tests the analysis module (`emseq_analysis.smk`): DMR calling → annotation
-   Both wrappers include the sample identity module. After a run of `workflows/test.smk`, `python tests/check_identity_outputs.py config/test.yaml` checks its outputs
-   `config/test.yaml` — shared test configuration defining samples, references, experiments, and conda environments

To run locally:  

    # Core pipeline
    snakemake -s workflows/test.smk --configfile config/test.yaml --cores 4 --use-conda --resources concurrency=100
    
    # Analysis pipeline (requires core outputs + external repos)
    snakemake -s workflows/test-analysis.smk --configfile config/test.yaml --cores 4 --use-conda --resources concurrency=100


<a id="test-data-limitations"></a>

## Test data limitations

The in-repo test data is subsetted to chr22 to keep the repository small. This is sufficient for validating the full core pipeline and the DMR/annotation portion of the analysis pipeline. Two analysis features are excluded from CI testing and included as commented-out targets in the test wrapper:  

-   **Methylation haplotypes** (mHapTools/mhaptk) — mHapTools requires C++ compilation from source with a bundled htslib version; too fragile for CI runners.
-   **Tissue deconvolution** (wgbs\_tools/UXM) — requires broader genomic coverage than a single chromosome provides.

Both have been validated on production-scale data.  


<a id="continuous-integration"></a>

# Continuous Integration


[![test-data](https://img.shields.io/github/actions/workflow/status/jeszyman/emseq/test-data.yaml?branch=master&label=test-data)](https://github.com/jeszyman/emseq/actions/workflows/test-data.yaml)

**Core processing (emseq.smk):**

[![core-dry](https://img.shields.io/github/actions/workflow/status/jeszyman/emseq/smk-dry.yaml?branch=master&label=core-dry)](https://github.com/jeszyman/emseq/actions/workflows/smk-dry.yaml)
[![core-run](https://img.shields.io/github/actions/workflow/status/jeszyman/emseq/smk-run.yaml?branch=master&label=core-run)](https://github.com/jeszyman/emseq/actions/workflows/smk-run.yaml)

**Downstream analysis (emseq_analysis.smk):**

[![analysis-dry](https://img.shields.io/github/actions/workflow/status/jeszyman/emseq/smk-analysis-dry.yaml?branch=master&label=analysis-dry)](https://github.com/jeszyman/emseq/actions/workflows/smk-analysis-dry.yaml)
[![analysis-run](https://img.shields.io/github/actions/workflow/status/jeszyman/emseq/smk-analysis-run.yaml?branch=master&label=analysis-run)](https://github.com/jeszyman/emseq/actions/workflows/smk-analysis-run.yaml)


<a id="change-log"></a>

# Change Log

-   Development since last tag  
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-06-08 Mon] </span></span> methylKit: per-sample coverage normalization + per-experiment scratch isolation of destrand intermediates (unite + tiled) + guard restricting treatment to two groups; `emseq_filter_bam` prunes the BAM `@SQ` header to primary contigs; added `scripts/emseq_checks.R` data-integrity library; removed unused biscuit/testdata conda env yamls.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-08-13 Thu] </span></span> Removed mosdepth `--fast-mode` (`-x`) to fix PE overlap double-counting on short-insert libraries.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-11-20 Fri] </span></span> `emseq_methyldackel`, `emseq_methyldackel_spike` and `emseq_mbias` pass `--keepDiscordant`. MethylDackel ignores pairs without the proper-pair flag by default, which dropped the cfDNA fragments of about 280 bp or longer that `EMSEQ_PAIR_FILTER` keeps. On spike-in alignments the option changes little: in one breast pilot library, 0 of 24 usable pUC19 reads and 197 of 37,444 usable lambda reads lacked the flag (usable means MAPQ 10 or more and not marked QC-fail). Host methylation tables made between <span class="timestamp-wrapper"><span class="timestamp">[2026-09-25 Fri] </span></span> and this date need a rerun of `emseq_methyldackel`.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-11-22 Sun] </span></span> Methylation calling for the sample and for the spike-in controls excludes the first five bases of read 2 by default (`--nOT 0,0,0,5 --nOB 0,0,5,0`). Tables made before this change count those bases.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-11-24 Tue] </span></span> `emseq_dedup` gives its name sort and its coordinate sort separate samtools temporary-file prefixes; with one shared prefix the two sorts in the pipe collided at production depth ("File exists"). `EMSEQ_PAIR_FILTER` compares the strand bits of the two mates as true or false; from <span class="timestamp-wrapper"><span class="timestamp">[2026-09-25 Fri] </span></span> to this date it kept one mate and dropped the other when both mates mapped to the reverse strand (flags 113 and 177).
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-11-25 Wed] </span></span> The controls are aligned to one reference that holds the sample genome and every control (`emseq_align_bwameth_spike`), and `emseq_split_spike` writes the alignments of each control. Aligned to pUC19 alone, sample reads were counted as pUC19 and lowered its methylation (82.8% against 96.9% in 10.1 million trimmed read pairs of one sheared-DNA library). **Breaking:** wrappers must define `spike_host_ref`, the sample reference that the controls are aligned together with, and the combined reference is indexed once (about 2.3 hours for hg38 with `bwa-mem2 index`). Sample results are unchanged. The control tables of a project made before this change have the same names and count sample reads, so delete the files in `emseq/spike/` before the next run.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> Added the optional module `workflows/emseq_identity.smk`, which compares the SNP genotypes of every pair of libraries and checks them against the sample key. It has its own conda environment, and a wrapper that does not include it plans the same jobs as before.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> `emseq_align_biscuit` passes the alignments through `samtools fixmate`. BISCUIT writes the same sign of fragment length on both mates, so `EMSEQ_PAIR_FILTER` dropped one mate of each pair it kept and `emseq_dedup` stopped on the lone mate. BISCUIT alignments could not be deduplicated from <span class="timestamp-wrapper"><span class="timestamp">[2026-09-25 Fri] </span></span> to this date.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> `emseq_annotate_methylkit.R` downloads the CpG island table from hgdownload.soe.ucsc.edu. The certificate of hgdownload.cse.ucsc.edu no longer matches that name, so the download failed and `emseq_analysis_annotate_cpg` stopped.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-12-31 Thu] </span></span> The emseq conda environment pins Python 3.13 and R 4.1. Without the pins conda did not finish solving the environment on a machine with a GPU.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2027-01-01 Fri] </span></span> `tools/get_test_data.sh` retries a file that ENA refuses, downloads a file again when the transfer stops early, and indexes the chr22 blacklist once the compressed file is complete. ENA at times answers 403 for a run it holds, so the script reports a run as missing only when ENA answers 404.
-   wf/emseq/v5.1.0  
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-04-07 Tue] </span></span> Parameterized `align_method` in modules:  
        -   New required wrapper variable `emseq_align_methods` — list of alignment methods to run. Replaces hardcoded `["biscuit","bwa_meth"]` in `emseq_multiqc` and `emseq_analysis_uxm_deconv` rules.
        -   Wrappers must now define `emseq_align_methods` before including modules. Updated `test.smk`, `test-analysis.smk`, README documentation, and module header comments.
        -   Removed obsolete `test-wrap.smk` wrapper and old untangled development workflow from `emseq.org`.
-   wf/emseq/v5.0.0  
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-03-31 Tue] </span></span> Two-module architecture with comprehensive documentation:  
        -   Split README into per-module documentation (intro, wrapper variables, processing steps, DAG, outputs).
        -   Added Configuration section: YAML/wrapper architecture, analysis module setup, resource management with basecamp concurrency model.
        -   Section banners and rationale comments throughout both modules.
        -   Updated Writeup section for two-module split.
        -   Biscuit align: added `samtools view -u -t ref.fai` pipe fix.
        -   Relocated orphaned R scripts to active Methylkit section; removed duplicates.
        -   Untracked stale `diff/` files.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-03-31 Tue] </span></span> CI overhaul:  
        -   Added analysis CI workflows (`smk-analysis-dry`, `smk-analysis-run`). All four CI workflows pass.
        -   Analysis CI tests DMR + annotation; haplotypes and deconvolution excluded (validated on production data only).
        -   Added `--conda-frontend conda` to all CI workflows (mamba prefix collision workaround).
        -   Added test reference fixtures: chr22 CpG ref, MHB BED, UXM atlas subset.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-03-31 Tue] </span></span> Resource and architecture changes:  
        -   Reverted to direct thread/concurrency values per rule (basecamp pattern).
        -   Removed project-specific AERO wrapper files.
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-03-25 Wed] </span></span> Production validation fixes:  
        -   Added `mkdir -p` to `emseq_align_bwameth_spike` shell block for samtools sort tmp dir.
        -   Added `wildcard_constraints: experiment = "[^.]+"` to `emseq_analysis_methylkit_unite` and `emseq_analysis_methylkit_diff` to prevent greedy matching of `.tiled` suffix.
        -   Haplotype conda env: added `mhaptk`, `pandas`, `matplotlib`, `scipy`, `seaborn`, `tqdm` as pip deps.
        -   Fixed mosdepth quantize string bug (single → global comma replacement).
    -   <span class="timestamp-wrapper"><span class="timestamp">[2026-03-16 Mon] </span></span> Added emseq\_analysis.smk module: DMR (migrated from emseq.smk), methylation haplotypes (mHapTools/mhaptk), tissue deconvolution (wgbs\_tools/UXM), CpG annotation. New conda envs, test-analysis.smk wrapper, reference preparation docs.
    -   Added CI workflows: core dry-run, core full run, analysis dry-run, analysis full run.
-   wf/emseq/v4.0.0  
    -   Minor testing updates
    -   Fixed test.yaml file locations
    -   Changed bam filtering step to remove duplicates marked by dupsifter. So rule emseq\_dedup MARKS duplicates while rule emseq\_filter\_bam removes them as part of \`samtools view -@ {threads} -u -f 2 -q 30 -F 3840 "{input.bam}\`
    -   Changed mosdepth to take filtered bam and quantify by keep.bed, ignoring filtered regions in depth calculation.
    -   Conforms to [v1.3 snakemake style guide](https://github.com/jeszyman/basecamp/blob/v1.3.0/docs/snakemake-style-guide.md)
-   wf/emseq/v3.1.0  
    -   <span class="timestamp-wrapper"><span class="timestamp">[2025-09-19 Fri] </span></span> Added a first github workflow test
    -   <span class="timestamp-wrapper"><span class="timestamp">[2025-09-19 Fri] </span></span> Robust annotation of methylkit outputs validated as rscript
    -   <span class="timestamp-wrapper"><span class="timestamp">[2025-09-19 Fri] </span></span> Added mature github tests for building in-repo test data and smk\_dry
-   <span class="timestamp-wrapper"><span class="timestamp">[2025-09-19 Fri] </span></span> Updated EM-seq main pipeline to wf/emseq/v3.0.0.  
    -   Includes in-repo small test data for a complete run of emseq.smk
    -   Includes test.smk wrapper and corresponding test.yaml for in-repo small test run
    -   emseq.smk expanded to include differential methylation from nested list map
    -   Many small fixes for consistent naming and run condition optimization
-   <span class="timestamp-wrapper"><span class="timestamp">[2025-09-18 Thu] </span></span> Updated EM-seq main pipeline to wf/emseq/v2.0.0. Mainly improved and simplified variable naming.

