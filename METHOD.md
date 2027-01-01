
# Introduction

Enzymatic methyl sequencing (EM-seq) measures cytosine methylation at single-base resolution without bisulfite. The TET2 enzyme oxidizes 5-methylcytosine and 5-hydroxymethylcytosine, and the APOBEC3A deaminase then converts the unprotected cytosines to uracil, which is copied as thymine during amplification (<a href="#citeproc_bib_item_12">Vaisvila et al. 2021</a>). A methylated cytosine therefore reads as C and an unmethylated cytosine as T, as in a bisulfite library, and EM-seq reads are analyzed with the aligners and callers written for bisulfite sequencing (<a href="#citeproc_bib_item_10">New England Biolabs 2023</a>). The enzymatic conversion works from picograms of DNA (<a href="#citeproc_bib_item_12">Vaisvila et al. 2021</a>), which suits plasma cell-free DNA (cfDNA), where a blood draw yields nanograms.  

This pipeline takes paired-end EM-seq reads to per-CpG methylation calls with their quality measures, and from the calls to differential methylation, methylation haplotypes, and tissue-of-origin fractions. It was written for plasma cfDNA. Plasma fragments are short, with a modal length near 167 bp, and they are cut at preferred positions and carry single-stranded overhangs. Several steps that are routine for sheared genomic DNA behave differently on such fragments, and the pipeline's departures from common practice are stated with the measurement behind them under [Design decisions](#design-decisions).  

This report first follows the data through the pipeline ([Figure 1](#fig-core-dataflow)), from trimming and alignment to methylation calling, the spike-in controls, and quality control, and then describes the downstream analyses and the output files. The closing sections give the design decisions, the limitations, and the prior work that the pipeline draws on.  


# Overview and data flow

The input is paired-end reads from an EM-seq library, as one pair of FASTQ files per library. The outputs are a per-CpG table of methylated and unmethylated calls for each library, quality-control reports, and cohort tables of differential methylation, methylation haplotypes, and tissue-of-origin fractions.  

<a id="fig-core-dataflow"></a>
![**The core processing rules and their dependencies.** Rule graph of `workflows/emseq.smk` as drawn by Snakemake for the in-repository test libraries, which are aligned with both bwa-meth and BISCUIT.](resources/test_smk.png)
*Figure 1: **The core processing rules and their dependencies.** Rule graph of `workflows/emseq.smk` as drawn by Snakemake for the in-repository test libraries, which are aligned with both bwa-meth and BISCUIT.*  

The stages of [Figure 1](#fig-core-dataflow) are listed in order with the Snakemake rules that run them. Core processing is in [`emseq.smk`](workflows/emseq.smk), downstream analysis is in [`emseq_analysis.smk`](workflows/emseq_analysis.smk), and a project wrapper sets the configuration and includes both (<a href="#citeproc_bib_item_9">Mölder et al. 2021</a>).  

1.  **Reference indexing**, run once per reference (`emseq_bwa_meth_index`, `emseq_biscuit_index`). The reference FASTA is converted in silico and indexed for the chosen aligner.
2.  **Trimming** (`emseq_fastp`). Adapter sequence is removed from both mates.
3.  **Alignment** (`emseq_align_bwameth`, `emseq_align_biscuit`). Trimmed pairs are aligned to the converted reference and sorted by coordinate.
4.  **Duplicate marking** (`emseq_dedup`). Pairs that pass the pair test are kept, and duplicates among them are flagged.
5.  **Filtering** (`emseq_filter_bam`). Flagged duplicates, low mapping quality, and reads outside the kept regions are removed.
6.  **Methylation calling** (`emseq_methyldackel`, `emseq_make_single_methylkit_amp_obj`). Methylated and unmethylated calls are counted at each CpG and stored as an indexed table.
7.  **Spike-in controls** (`emseq_align_bwameth_spike`, `emseq_split_spike`, `emseq_methyldackel_spike`). The trimmed reads are aligned to one reference that holds the sample genome and both controls, the alignments of each control are separated, and control methylation is counted.
8.  **Quality control** (`emseq_fastqc`, `emseq_mosdepth`, `emseq_mbias`, `emseq_samtools_stats`, `emseq_multiqc`). Read quality, coverage, methylation by read position, and alignment statistics are collected into one report.
9.  **Downstream analysis** (the rules of `emseq_analysis.smk`). Libraries are compared between two groups, read-level methylation patterns are summarized, and tissue-of-origin fractions are estimated.


# Trimming

Adapters are removed with [fastp](https://github.com/OpenGene/fastp) (<a href="#citeproc_bib_item_3">Chen et al. 2018</a>) with adapter detection for paired-end reads switched on (`--detect_adapter_for_pe`). Adapter removal matters more in a converted library than in an ordinary one. The EM-seq adaptor is synthesized with methylated cytosines so that it survives conversion, and an untrimmed adaptor base therefore enters the calls as a methylated cytosine at the 3' end of the read. Plasma fragments are often shorter than the read, so a large share of plasma reads run into the adaptor.  

Read-level quality filtering is switched off (`--disable_quality_filtering`), and no fixed number of bases is clipped from either end of either mate. Low-quality bases are instead excluded when methylation is counted, by the base-quality threshold of the caller, so that they still contribute to alignment. A read shorter than 15 bases after adapter removal is discarded, which is the fastp default, and discarded reads are written to a separate file. The reason no bases are clipped is given under [Read-end handling](#read-end-handling).  


# Alignment

Reads are aligned with [bwa-meth](https://github.com/brentp/bwa-meth), which converts the reference and the reads in silico (C to T in read 1 and G to A in read 2), aligns the converted reads with BWA-MEM, and restores the original read sequence in the output so that the caller can read the methylation state. The reference index is built once per reference with `bwameth.py index-mem2`. [BISCUIT](https://github.com/huishenlab/biscuit) (<a href="#citeproc_bib_item_14">Zhou et al. 2024</a>) is available as a second aligner, and the wrapper variable `emseq_align_methods` sets which aligners run. Alignments are sorted by coordinate with samtools (<a href="#citeproc_bib_item_6">Li 2011</a>). A library can be aligned to more than one reference in one run, and the reference name is part of each output file name.  


# Duplicate marking and filtering

Read pairs are first tested for a plausible fragment. A pair is kept when both mates are mapped to the same chromosome, face each other, and span a fragment of at most 1,000 bp. The aligner's proper-pair flag is left unused here, for the reason given under [Pairs without the proper-pair flag](#pairs-without-the-proper-pair-flag). Duplicates among the kept pairs are flagged with [dupsifter](https://github.com/huishenlab/dupsifter).  

Duplicates are flagged in one rule and removed in the next. The filtering rule keeps pairs that pass the same pair test with a mapping quality of 30 or more, and removes secondary and supplementary alignments, alignments flagged as failing quality control, and flagged duplicates (`samtools view -q 30 -F 3852`). It then removes reads that overlap a blacklist BED and keeps reads within a keep BED, such as the autosomes and sex chromosomes of GRCh38. Last, the sequence dictionary of the BAM header is cut down to the primary chromosomes, so that the caller and the coverage tools see a primary-only alignment when the reference carries decoy and unplaced contigs.  


# Methylation calling

Methylation is counted with [MethylDackel](https://github.com/dpryan79/MethylDackel) (`extract --methylKit --keepDiscordant`, version 0.6.1) on the filtered alignment. A call is the base a read shows at a reference CpG: C for methylated and T for unmethylated on a read from the original top strand, and G and A on a read from the original bottom strand. MethylDackel counts a base when its quality is 5 or more and its alignment has a mapping quality of 10 or more, which the filter has already raised to 30. Where the two mates of a pair overlap, the position is counted once for the pair. The option `--keepDiscordant` makes MethylDackel count pairs whose proper-pair flag is unset, which it otherwise ignores.  

The first five sequenced bases of read 2, which lie at the filled-in 3' end of the original strand, are excluded from the counts with the options of the NEB EM-seq pipeline (`--nOT 0,0,0,5 --nOB 0,0,5,0`), and the same bases are excluded on the spike-in controls. The measurement behind that choice is under [Read-end handling](#read-end-handling). The per-CpG counts are then loaded into [methylKit](https://github.com/al2na/methylKit) (<a href="#citeproc_bib_item_1">Akalin et al. 2012</a>) with a minimum coverage set in the configuration (`emseq-mincov`) and written as a tabix-indexed table, one per library.  


# Spike-in controls

The EM-seq kit supplies two control DNAs that are added to each sample before library preparation: unmethylated lambda DNA, and pUC19 DNA methylated at CpG sites. Lambda measures conversion. A cytosine that reads as methylated in lambda escaped conversion, so lambda methylation is the non-conversion rate of the library, and it is expected to be below 1%. pUC19 measures protection. A CpG that reads as unmethylated in pUC19 was converted despite its methylation, and pUC19 CpG methylation is expected to be above 90% (<a href="#citeproc_bib_item_12">Vaisvila et al. 2021</a>; <a href="#citeproc_bib_item_2">Chauhan et al. 2024</a>; <a href="#citeproc_bib_item_10">New England Biolabs 2023</a>).  

The trimmed reads of each library are aligned with bwa-meth to one reference that holds the sample genome, lambda, and pUC19. The sample results come from a separate alignment to the sample genome alone. The primary alignments of pairs placed on one control are kept without duplicate marking, and methylation is counted with the same MethylDackel command as for the sample. Alignment to a control alone counts sample reads that match it partially. In 10,140,172 trimmed read pairs of one sheared-DNA library, pUC19 CpG methylation was 82.8% of 46,847 calls when the pairs were aligned to pUC19 alone and 96.9% of 39,946 calls with the combined reference, and lambda CpG methylation was 0.41% and 0.14% ([results/end-handling-public-sheared-controls/control\_alignment\_check.tsv](results/end-handling-public-sheared-controls/control_alignment_check.tsv)). The reads behind the lower value are described under [Read-end handling](#read-end-handling). A library that was prepared without a control still gave alignments to that control's reference when the control was aligned alone, because short stretches of sample reads match it. bwa-meth flags most of these partial alignments as failing quality control and MethylDackel leaves them out, but some pass. In 8 plasma libraries prepared without pUC19, aligned in this way, 240 reads in total were counted on the pUC19 reference, with 4.8% CpG methylation over 651 calls. A pUC19 table with a few hundred calls and low methylation therefore indicated a control that was never added.  


# Quality control

Read quality is reported before and after trimming with FastQC, and fastp writes its own trimming report. Coverage is profiled on the filtered alignment with [mosdepth](https://github.com/brentp/mosdepth) (<a href="#citeproc_bib_item_11">Pedersen and Quinlan 2018</a>), which gives the depth distribution, the depth within the kept regions, and the share of bases at or above each depth threshold set in the configuration. Alignment statistics come from `samtools stats` and `samtools flagstat` on the filtered alignment.  

Methylation by read position is tabulated with `MethylDackel mbias` on the duplicate-marked alignment, before the mapping-quality and region filters. MethylDackel leaves out flagged duplicates by default, so the table excludes them as the calls do. The table gives, for each strand and mate, the methylated and unmethylated calls at each position along the read, which is the form in which a position-dependent bias is looked for in converted libraries (<a href="#citeproc_bib_item_5">Hansen, Langmead, and Irizarry 2012</a>). [MultiQC](https://github.com/MultiQC/MultiQC) collects the reports of all libraries into one page.  


# Sample identity check

An optional module, `workflows/emseq_identity.smk`, compares the genotypes of every pair of libraries in a run and checks them against the sample key, so that a swapped or mislabeled library is found before its group label is used. It runs only in a project whose wrapper includes it.  

[Somalier](https://github.com/brentp/somalier) 0.3.7 counts the alleles of each library at its published list of 17,766 common SNPs (GRCh38) and compares the genotypes of each pair. Conversion reads an unmethylated C as T, so at a C/T or G/A site an unmethylated reference allele can look like the alternate allele. The module keeps only the transversions, 4,552 sites. A site is genotyped in a library at a read depth of 7 or more, Somalier's default, which the configuration states (`min-depth`). The reads are those of the filtered bwa-meth alignment.  

Each pair is called from three values: Somalier's relatedness, the number of shared sites (autosomal sites genotyped in both libraries), and the number of opposite-homozygous sites, where one library is homozygous for the reference allele and the other for the alternate. Two libraries of one person have no such site apart from genotype error.  

<table id="tab-identity-calls" border="2" cellspacing="0" cellpadding="6" rules="groups" frame="hsides">
<colgroup>
<col  class="org-left" />

<col  class="org-left" />

<col  class="org-left" />

<col  class="org-left" />
</colgroup>
<thead>
<tr>
<th scope="col" class="org-left">Shared sites</th>
<th scope="col" class="org-left">Opposite-homozygous sites</th>
<th scope="col" class="org-left">Relatedness</th>
<th scope="col" class="org-left">Call</th>
</tr>
</thead>
<tbody>
<tr>
<td class="org-left">fewer than N</td>
<td class="org-left">any</td>
<td class="org-left">any</td>
<td class="org-left">not callable</td>
</tr>

<tr>
<td class="org-left">N or more</td>
<td class="org-left">fewer than k</td>
<td class="org-left">0.8 or more</td>
<td class="org-left">same person</td>
</tr>

<tr>
<td class="org-left">N or more</td>
<td class="org-left">k or more</td>
<td class="org-left">0.3 or less</td>
<td class="org-left">not the same person</td>
</tr>

<tr>
<td class="org-left">N or more</td>
<td class="org-left">any other combination</td>
<td class="org-left">any other value</td>
<td class="org-left">ambiguous</td>
</tr>
</tbody>
</table>

*Table 1: Calls of the sample identity check, with k = 1.*

The numbers were measured on prostate plasma EM-seq libraries, 248 libraries of 164 subjects aligned with bwa-meth. The cohort was split into two halves with no person in both, and only the first half, 125 libraries, was used.  

-   k is one more than the largest opposite-homozygous count among pairs at relatedness 0.952 or more. The count was 0 in all 46 such pairs, which shared 83 to 1,779 sites, so k is 1.
-   p, the opposite-homozygous rate expected of two people, is 0.0587. It is the 5th percentile of the rate over 2,901 pairs of filtered alignments at relatedness 0.296 or less that shared at least 400 sites. The median rate was 0.072. A low percentile covers pairs with a lower rate than most, such as pairs of similar ancestry.
-   N, the minimum number of shared sites, is the larger of two counts. The first is the smallest number of sites at which fewer than one pair of different people in the whole run is expected to show fewer than k opposite-homozygous sites. It rises with the number of pairs, from 63 sites for 10 libraries to 171 for 248. The second is a fixed floor of 31 sites for small runs. The floor was found by repeating the comparison on random subsets of the sites. Among 232,500 such pairs, a pair of different people was called the same person at up to 30 shared sites and at no higher count, and no same-person pair was called different ([changes.tsv](results/sample-identity/changes.tsv), [numbers.json](results/sample-identity/numbers.json)).

The relatedness limits of 0.8 and 0.3 come from the whole cohort, where same-person pairs read 0.952 or more and pairs of different people 0.296 or less.  

The sample key lists the subject of each library. Each library gets one verdict against it.  

-   Contradicted: the library is the same person as a library of another subject, or the libraries of its subject fall into two or more groups that are not the same person. In the second case every library of those groups is contradicted, because the genotypes do not show which label is wrong.
-   Confirmed: the library is not contradicted and is the same person as another library of its subject.
-   Unconfirmed: neither, with the reason, for example that its subject has no other library or that none of its pairs is callable.
-   Not in key: the key has no row for the library. Its same-person matches are listed.

An empty list of flagged pairs clears only the confirmed libraries. Without a key, libraries are grouped by their same-person calls and nothing is flagged. Extracts from earlier runs of a cohort can be added, and the check then covers the libraries of all runs. A flagged pair does not stop the workflow. The X and Y read depth of each library relative to its autosomes is reported beside the sex in the key, and no sex is inferred.  

The module was run on all 248 libraries, with one batch of 90 as the earlier run, and compared with a Somalier run on the same libraries from <span class="timestamp-wrapper"><span class="timestamp">[2026-11-18 Wed]</span></span>. All 19 pairs that disagreed with the key in that run were flagged, and no other pair was. Of the 29,398 pairs called in that run, 28,623 kept their call and 775 shared fewer than 171 sites and were not callable. No pair was ambiguous and no call was reversed. In the second half of the cohort, which played no part in k, p, or the floor, the 8 disagreements were flagged and no other pair. The relatedness limits were set on both halves, so this does not test them. The methylation signature of repeat elements is a label that does not use genotypes, and the highest relatedness among callable second-half pairs that it assigns to different people was 0.204.  

The check has these limits.  

-   A library with failed conversion, or a very shallow one, is not callable. It is unconfirmed and never contradicted.
-   N rises with the size of the run, so a shallow library that is callable in a small run may not be in a large one. In the cohort above, 4 of 87 same-person pairs shared fewer than 171 sites, and five libraries of two subjects were unconfirmed for this reason.
-   A subject with one library among the run and the earlier extracts cannot be checked. A swap between two such subjects is not detected. In the cohort above this held for 82 of 248 libraries.
-   Relatives read near 0.5 and come out ambiguous. The check does not report relatedness between subjects.
-   k was measured on same-person pairs that share up to 1,779 sites. Deeper libraries, such as tissue, share more sites, and one genotype error then makes a same-person pair ambiguous.
-   The transversion restriction, k, p, the floor, and the relatedness limits were measured on plasma cfDNA aligned with bwa-meth at one minimum depth. BISCUIT alignments, tissue, and other depths are untested.
-   Copy-number change of X and Y in plasma with a high tumor fraction shifts the X and Y depths, which can then disagree with the key's sex without a swap.
-   Copy-number change can lower the relatedness of a tumor-rich and a tumor-poor library of one person. Loss of heterozygosity does not turn a homozygous site into the opposite homozygote, which is why the opposite-homozygous count is part of the call.


# Downstream analysis

Differential methylation is called with methylKit between the two groups of an experiment, which the configuration defines as a list of libraries with a group label for each (`meth-map`). Per-library coverage is normalized, the libraries are united over the CpGs covered in at least a set number of libraries per group, and a difference is tested at each CpG and in windows of a set width. An experiment must have exactly two groups, and the scripts stop otherwise, because the difference that methylKit reports is unreliable with more than two groups. Significant CpGs and windows are annotated with [annotatr](https://github.com/rcavalcante/annotatr) for CpG islands, shores, shelves, promoters, exons, and introns.  

Methylation haplotypes describe the methylation of consecutive CpGs on single molecules. The filtered alignment is converted to the mhap format with [mHapTools](https://github.com/butyuhao/mHapTools), and the methylated haplotype load, the proportion of discordant reads, and the methylation entropy are computed for each methylation haplotype block (<a href="#citeproc_bib_item_4">Guo et al. 2017</a>) with mhaptk.  

Tissue-of-origin fractions are estimated with UXM against a reference atlas of cell-type methylation (<a href="#citeproc_bib_item_7">Loyfer et al. 2023</a>). Contig names are first rewritten to the form wgbstools expects, and per-read methylation patterns are written with `wgbstools bam2pat` (<a href="#citeproc_bib_item_8">Loyfer, Rosenski, and Kaplan 2026</a>). The in-repository test covers differential methylation and annotation. The haplotype and deconvolution rules need compiled external tools and a genome-wide reference, and they are run on full data sets outside the test.  


# Pipeline outputs

The files a library or an experiment produces are listed in [Table 2](#tab-outputs). Paths are relative to the data directory set in the configuration, and the placeholders stand for the library, the reference, the aligner, and the experiment.  

<table id="tab-outputs" border="2" cellspacing="0" cellpadding="6" rules="groups" frame="hsides">
<colgroup>
<col  class="org-left" />

<col  class="org-left" />
</colgroup>
<thead>
<tr>
<th scope="col" class="org-left">File</th>
<th scope="col" class="org-left">Content</th>
</tr>
</thead>
<tbody>
<tr>
<td class="org-left"><code>emseq/fastqs/{lib}.trimmed_{R1,R2}.fastq.gz</code></td>
<td class="org-left">Adapter-trimmed reads</td>
</tr>

<tr>
<td class="org-left"><code>emseq/bams/{lib}.{ref}.{aligner}.coorsort.deduped.bam</code></td>
<td class="org-left">Pairs that pass the pair test, with duplicates flagged</td>
</tr>

<tr>
<td class="org-left"><code>emseq/bams/{lib}.{ref}.{aligner}.coorsort.filt.bam</code></td>
<td class="org-left">Filtered alignment that the caller reads</td>
</tr>

<tr>
<td class="org-left"><code>emseq/meth/{lib}.{ref}.{aligner}_methyldackel_CpG.methylKit</code></td>
<td class="org-left">Per-CpG coverage and percent methylated, as MethylDackel writes it</td>
</tr>

<tr>
<td class="org-left"><code>emseq/dmr/tabix/{lib}.{ref}.{aligner}.methyldackel.txt.bgz</code></td>
<td class="org-left">The same calls as a tabix-indexed methylKit table</td>
</tr>

<tr>
<td class="org-left"><code>emseq/spike/{lib}.{control}.{aligner}_methyldackel_CpG.methylKit</code></td>
<td class="org-left">Per-CpG calls on the lambda or pUC19 reference</td>
</tr>

<tr>
<td class="org-left"><code>emseq/qc/{lib}.{ref}.{aligner}_emseq_mbias.txt</code></td>
<td class="org-left">Methylated and unmethylated calls by strand, mate, and read position</td>
</tr>

<tr>
<td class="org-left"><code>emseq/qc/mosdepth_{lib}.{ref}.{aligner}.mosdepth.summary.txt</code></td>
<td class="org-left">Depth summary, with distribution, threshold, and quantized tracks beside it</td>
</tr>

<tr>
<td class="org-left"><code>emseq/qc/multiqc.html</code></td>
<td class="org-left">Collected quality report for all libraries</td>
</tr>

<tr>
<td class="org-left"><code>emseq/dmr/diff/methylDiff_{experiment}.txt.bgz</code></td>
<td class="org-left">Per-CpG differences between the two groups</td>
</tr>

<tr>
<td class="org-left"><code>emseq/dmr/diff/methylBase_{experiment}.tiled.txt.bgz</code></td>
<td class="org-left">United methylation in windows</td>
</tr>

<tr>
<td class="org-left"><code>emseq/dmr/annotation/{experiment}_annotated.tsv</code></td>
<td class="org-left">Differentially methylated regions with genomic annotation</td>
</tr>

<tr>
<td class="org-left"><code>emseq/haplotype/{lib}.{ref}.{aligner}_mhl.txt</code></td>
<td class="org-left">Haplotype metrics per methylation haplotype block</td>
</tr>

<tr>
<td class="org-left"><code>emseq/deconv/uxm_results.csv</code></td>
<td class="org-left">Tissue-of-origin fractions for all libraries</td>
</tr>
</tbody>
</table>

*Table 2: Output files of the core processing and the downstream analysis.*


<a id="design-decisions"></a>

# Design decisions


<a id="read-end-handling"></a>

## Read-end handling

Methylation is counted with the first five sequenced bases of read 2 excluded. End repair fills recessed 3' ends with unmethylated cytosine before conversion, so the last bases of each original strand read as unmethylated whatever the template carried. Read 2 starts on that end, and read 1 reaches it on fragments no longer than the read. In one plasma cfDNA library carrying both spike-in controls (463,461 usable pUC19 reads), pUC19 CpG methylation was 18.1% at the base that begins read 2 and 57.8% at the last base of read 1, compared to 96.8% in the middle of the read. At the two 5' ends it was 99.2% and 97.5% ([Figure 2](#fig-end-handling-controls)). Lambda stayed at or below 2.1% at all four read ends.  

The loss is therefore at the 3' end of the original strand and absent from the 5' end. The clip of 10 bases from both ends of both mates that [Bismark](https://github.com/FelixKrueger/Bismark/blob/master/docs/src/content/docs/usage/library-types.md) recommends for EM-seq would remove correctly called bases at the 5' ends. The [NEB EM-seq pipeline](https://github.com/nebiolabs/EM-seq) instead excludes bases at the start of read 2 when methylation is counted (`--nOT 0,0,0,5 --nOB 0,0,5,0`). On read pairs constructed by hand, those options excluded 4 or 5 bases of read 2 and left the same bases counted from read 1 where the two mates overlapped ([tests/unit/test\_methyldackel\_bounds.py](tests/unit/test_methyldackel_bounds.py)). On fragments no longer than the read, which are common in plasma, an exclusion that names read 2 alone leaves the filled-in bases in the counts.  

<a id="fig-end-handling-controls"></a>
![**The methylated control loses methylation at the 3' end of the original strand.** CpG methylation of pUC19 and lambda by position from the read end, with panels grouped by the strand end that the read end covers. n = 1 plasma cfDNA library. Bands are 95% Wilson intervals.](resources/figures/validation_end_handling_plasma-spiked.png)
*Figure 2: **The methylated control loses methylation at the 3' end of the original strand.** CpG methylation of pUC19 and lambda by position from the read end, with panels grouped by the strand end that the read end covers. n = 1 plasma cfDNA library. Bands are 95% Wilson intervals.*  

The loss was then measured on plasma reads themselves. Each CpG call was placed at its distance from the two ends of its original strand, on fragments of 160 bp or longer, where a base within 80 of one end is nearer that end than the other. The 5' end of a strand is not filled in, and over both strands the 5' and 3' tallies cover the same genomic positions, so the difference between the two ends at equal distance is the loss ([Figure 3](#fig-end-handling-strand-ends)). In 7 plasma libraries, methylation at the 3' end was 3.1% at the last base, 53.5% at base 10, and 71.6% at base 30, compared to 83.6% and 81.5% at bases 10 and 30 from the 5' end. The difference was 30.1 percentage points at base 10 (range 26.4 to 32.5 across libraries), 9.9 at base 30, and 5.7 at base 50, and it exceeded 5 points over 52 bases from the 3' end. On the pUC19 control of the library that carries it, the same difference exceeded 5 points over 12 bases. The loss in plasma is thus several times longer than on the fragmented control, consistent with the single-stranded overhangs of plasma fragments.  

Excluding read ends at calling removes part of the affected calls. The NEB options left 93.1% of the calls within the 52 bases nearest the 3' end in the counts, and a mask of 10 bases at both ends of both mates left 81.6%. Global CpG methylation over all calls was 74.5% with all positions counted, 75.5% with the NEB options, and 76.0% with the 10-base mask. The rise over all positions counted was 0.96 points (95% interval 0.91 to 1.01) for the NEB options and 1.43 points (1.34 to 1.53) for the 10-base mask, paired over the 7 libraries, with 2.0% and 12.0% of calls removed. Both masks therefore leave most of the loss in the counts.  

At equal distance from the 3' end, calls made by read 1 were 7.4 points higher than calls made by read 2 in plasma, and 1.9 points higher on pUC19. Read 1 reaches the 3' end only on fragments no longer than the read, so in plasma the two mates sample fragments of different lengths, and this comparison cannot tell an effect of the sequencing cycle from an effect of fragment length.  

<a id="fig-end-handling-strand-ends"></a>
![**Plasma reads lose methylation over tens of bases at the 3' end of the original strand.** CpG methylation by distance from the 5' and 3' ends of the original strand, on fragments of 160 bp or longer, counted once per fragment. Thick lines pool the libraries and thin lines are single libraries. Plasma, n = 7 libraries. pUC19, n = 1 library. Bands are 95% Wilson intervals.](resources/figures/validation_fragment_end_plasma-pilot.png)
*Figure 3: **Plasma reads lose methylation over tens of bases at the 3' end of the original strand.** CpG methylation by distance from the 5' and 3' ends of the original strand, on fragments of 160 bp or longer, counted once per fragment. Thick lines pool the libraries and thin lines are single libraries. Plasma, n = 7 libraries. pUC19, n = 1 library. Bands are 95% Wilson intervals.*  

The measures were repeated on public EM-seq data from another laboratory, four NEB libraries of BioProject PRJNA591788 (<a href="#citeproc_bib_item_12">Vaisvila et al. 2021</a>): two replicates of NA12878 genomic DNA sheared before library preparation (200 ng) and two replicates of cfDNA from the plasma of one donor (10 ng), all carrying lambda and pUC19. The cfDNA was not sheared, and its oxidation reaction had added DTT, but the two kinds of library otherwise followed one protocol. The controls were tallied on all read pairs and the human reads on a seeded subsample of 30 million read pairs per library. On pUC19, CpG methylation at the base that begins read 2 was 1.6% in the sheared-DNA libraries and 2.6% in the cfDNA libraries, compared to 85.8% and 97.4% in the middle of the read. The prediction that pUC19 and lambda would be unbiased at the other three read ends failed in both. The last base of read 1, which is also at the 3' end, was 64.4% and 92.8%, against 86.3% and 98.7% in the middle of the read. In the sheared-DNA libraries, 3 of the first 10 bases of read 1 and 7 of the last 10 of read 2 also differed from the middle of the read by more than 5 points. pUC19 methylation over all positions was 79.0% in the sheared-DNA libraries and 96.5% in the cfDNA libraries, where the paper reports about 96% for NA12878. The low value comes from human reads counted as pUC19. For these tallies control reads were aligned to the pUC19 sequence alone, and in one sheared-DNA library (SRR10532145, all reads, MAPQ 10 or higher) 129,225 of 427,034 aligned reads differed from pUC19 at 8 or more bases. Those reads were 2.4% methylated, and of 20,000 drawn from them 93% aligned to hg38. The 286,086 reads with at most 3 differences were 95.8% methylated, and 39 of 20,000 drawn from them aligned to hg38 ([results/end-handling-public-sheared-controls/puc19\_mismatch\_classes.tsv](results/end-handling-public-sheared-controls/puc19_mismatch_classes.tsv)). The pUC19 values of the sheared-DNA libraries by read position include these reads and are not read here as those of a fully methylated control. The paper aligned reads to one reference that held the human genome and the controls. When all reads of that run were aligned to hg38, lambda, and pUC19 together, pUC19 methylation was 95.7% of 1,714,378 calls. In one cfDNA library (SRR13076817, all reads) it was 96.7% by the same alignment, so the human reads had little effect there ([results/end-handling-public-sheared-controls/competitive\_alignment.tsv](results/end-handling-public-sheared-controls/competitive_alignment.tsv)). On human reads the length of the 3' loss depended on the source of the DNA ([Figure 4](#fig-end-handling-public-strand-ends)). In the sheared DNA, the difference between the 5' and 3' ends was 3.6 points at base 10 and exceeded 5 points over 5 bases, and the NEB options left 26.3% of the calls in those bases in the counts. In the cfDNA, the difference was 31.0 points at base 10, 13.0 at base 30, and 7.2 at base 80, the end of the measured range, and the NEB options left 94.5% of the calls within 80 bases of the 3' end in the counts. Part of the difference far from the end came from the 5' side: in the cfDNA, methylation 10 bases from the 5' end was 80.0%, compared to 72.1% over all calls. The NEB options raised global CpG methylation by 1.13 points in the cfDNA and 0.75 points in the sheared DNA. The long 3' loss of the pilot plasma libraries thus recurred in plasma cfDNA of one donor prepared in another laboratory, and it was limited to a few bases in sheared genomic DNA from the same study. The two kinds of library also differ in DNA input, and each is one sample, so the comparison does not separate fragment ends from input or measure variation between donors.  

<a id="fig-end-handling-public-strand-ends"></a>
![**In public EM-seq data, the 3' loss extends over tens of bases in cfDNA and over a few bases in sheared genomic DNA.** CpG methylation by distance from the 5' and 3' ends of the original strand, on fragments of 160 bp or longer, from a seeded subsample of 30 million read pairs per library. NEB libraries of BioProject PRJNA591788: cfDNA, n = 2 replicate libraries of one donor; sheared NA12878 DNA, n = 2 replicate libraries. Each line pools the two libraries of one kind.](resources/figures/validation_fragment_end_public-cfdna-host.png)
*Figure 4: **In public EM-seq data, the 3' loss extends over tens of bases in cfDNA and over a few bases in sheared genomic DNA.** CpG methylation by distance from the 5' and 3' ends of the original strand, on fragments of 160 bp or longer, from a seeded subsample of 30 million read pairs per library. NEB libraries of BioProject PRJNA591788: cfDNA, n = 2 replicate libraries of one donor; sheared NA12878 DNA, n = 2 replicate libraries. Each line pools the two libraries of one kind.*  

The two masks were also compared on a cohort large enough to show whether the change they make to the counts reaches a comparison between groups. We called 55 plasma cfDNA libraries of a breast cancer study with all aligned reads, 40 from patients in a second-line breast cancer cohort and 15 from healthy donors, once with all positions counted, once with the NEB options, and once with the 10-base mask. Global CpG methylation over autosomal calls rose by 0.95 points (95% interval 0.92 to 0.98) with the NEB options and by 1.55 points (1.50 to 1.60) with the 10-base mask (paired t test over libraries). The rise in patients minus the rise in healthy donors was -0.09 points (-0.14 to -0.03) and -0.14 points (-0.25 to -0.04) by Welch's t test. The patient minus healthy difference in global methylation was therefore -3.66 points (-4.88 to -2.45) with all positions counted, -3.75 with the NEB options, and -3.81 with the 10-base mask.  

Differentially methylated 10 kb tiles were then called between the two groups with methylKit (<a href="#citeproc_bib_item_1">Akalin et al. 2012</a>), with the breast study's coverage of at least 10 and at least 3 libraries per group, on 282,078 tiles. The methylation difference of each tile correlated with its value under all positions counted at r = 0.998 for the NEB options and r = 0.988 for the 10-base mask, and no tile called under two settings had differences of opposite sign. The masks called more tiles, however. At a q-value below 0.01 and a difference of at least 25 points, 76 tiles were called with all positions counted, 80 with the NEB options, and 94 with the 10-base mask, and the calls shared with all positions counted were 90% and 53% of the union of the two call sets. At a q-value below 0.05 and a difference of at least 10 points, the counts were 1,401, 1,535, and 1,640, and the shares 90% and 77%. Excluding read ends thus moved the group difference in global methylation by less than a fifth of a point, but it changed which tiles a study of this size reports, by about half of the strict call set for the 10-base mask. The cohort comes from one study, the 3' loss itself was not measured in it, and both masks leave most of the loss in the counts, so the effect of the full loss on a group comparison is not known from it.  

The pipeline excludes the NEB bases, which lie in the filled-in 3' end, and does not use the 10-base mask, which also removes correctly called bases at the 5' ends. The rest of the 3' loss stays in the counts. JEEPERS, which corrects the calls at filled-in 3' ends from other fragments that cover the same CpGs, was tested on chromosome 22 of one deep plasma library. Within 10 bases of the 3' end, the share of calls that agreed with the call on the partner strand of the same fragment rose from 61.5% to 84.4% (difference 22.9 points, 95% interval 18.8 to 26.9), from 872 uncorrected calls and 865 JEEPERS calls. Writing the majority call of the other fragments at each CpG that JEEPERS marks, in place of JEEPERS's own call, gave 85.0% of 872 in the same bases (difference −0.6 points, −4.0 to 2.8), so a gain of one call over the other was not detected at this n ([results/jeepers-test-plasma-spiked/second-run/opposite\_strand.tsv](results/jeepers-test-plasma-spiked/second-run/opposite_strand.tsv)). On chromosomes 1 to 22 of the same library, agreement within 10 bases rose from 57.7% of 54,674 uncorrected calls to 83.6% of 54,667 JEEPERS calls (difference 25.8 points, 25.3 to 26.4). At the CpGs that JEEPERS marks, the majority call agreed with the partner strand in 78.6% of 68,077 calls and JEEPERS's own call in 77.2% of 67,248 (difference 1.4 points, 1.0 to 1.9), and the majority call agreed more often on each of the 22 chromosomes. By the rule fixed before this run, the majority call is the one to write at those CpGs. Within 10 bases of the 3' end, a difference between the two calls was not detected (0.1 points in favor of JEEPERS, −0.4 to 0.5). The intervals treat calls as independent. The unmodified JEEPERS code stopped with an error in 58 of 1,546 blocks, which held 3.9% of the fragment rows and were left out of the comparison ([results/jeepers-genome-plasma/agreement\_pooled.tsv](results/jeepers-genome-plasma/agreement_pooled.tsv)). One pass over the 22 chromosomes took about 62 hours of summed run time with 6 processes per chromosome, and the two passes of the test took 16 hours with 8 chromosomes at once on a 96-CPU machine that also ran other jobs, and memory summed over all Python processes peaked at 332 GB.  


<a id="pairs-without-the-proper-pair-flag"></a>

## Pairs without the proper-pair flag

BWA-MEM sets the proper-pair flag from a range of fragment lengths that it infers for each batch of reads. In a plasma library that range is narrow, because most fragments are close to 167 bp, and pairs from longer fragments are left unflagged although they are correctly placed. A filter on the flag then removes the fragments of two nucleosomes and longer. The pipeline tests each pair directly, for the same chromosome, inward orientation, and a fragment of at most 1,000 bp, in both the duplicate-marking rule and the filtering rule ([tests/unit/test\_pair\_filter.py](tests/unit/test_pair_filter.py)).  

MethylDackel applies the flag a second time. By default it ignores a pair whose flag is unset, which would discard at calling the pairs that the pair test keeps. The calling commands therefore pass `--keepDiscordant` ([tests/unit/test\_methyldackel\_unflagged\_pairs.py](tests/unit/test_methyldackel_unflagged_pairs.py)).  


## Duplicates flagged before removal

Duplicate marking and duplicate removal are separate rules, so that the alignment with duplicates flagged but present remains on disk beside the filtered one. The flagged alignment holds the pairs of all mapping qualities and regions, and it is the input for methylation by read position and for any analysis that needs the pairs the filter removes.  


# Limitations


## End-repair fill-in is uncorrected

The methylation loss at the 3' end of each original strand enters the per-CpG counts. In plasma it exceeded 5 percentage points over 52 bases from the 3' end ([Read-end handling](#read-end-handling)), which is a large part of a fragment near 167 bp, and neither read-end mask tested removes most of it. The loss has been reported to be larger in plasma from patients with cancer than in plasma from controls (<a href="#citeproc_bib_item_13">Wang et al. 2026</a>), so it can differ between the groups a study compares. The plasma measurement rests on 7 libraries from one sequencing run at about 2 million read pairs each, on fragments of 160 bp or longer, and the control measurement on one library.  


## Spike-in reads in the sample alignment

The sample reference holds no lambda or pUC19 sequence, so a control read can align to a human locus and be counted there. In two public libraries, read pairs placed on lambda or pUC19 by the combined reference were realigned to hg38 alone. Of 2,697,840 control reads in one sheared-DNA library, 3,829 (0.14%) passed the MAPQ and pair filters, and 3,808 of these remained on autosomes outside the blacklist, in 193 windows of 10 kb. Of 3,512,404 control reads in a 2% sample of one cfDNA library, 8,114 (0.23%) passed, and 7,945 remained, in 613 windows ([results/end-handling-public-sheared-controls/control\_reads\_in\_human\_results.tsv](results/end-handling-public-sheared-controls/control_reads_in_human_results.tsv)). Duplicates were not removed in these counts. A library with a larger control share holds more such reads, and the share by arm of a study was not measured.  

Adding the controls to the sample reference would place the control reads on the controls. The sample results are nevertheless taken from the alignment to the sample genome alone. We compared the two alignments on 8,176,463 trimmed read pairs of one cfDNA library from one donor (SRR13076817, 1.6% control pairs) with the read filters of the pipeline, except duplicate and blacklist removal. The human genome alone was aligned in two random orders of the pairs, and the human genome with lambda and pUC19 in the first of these orders. A rule fixed before the run kept the human-only alignment for the sample results unless the difference in tile methylation between the combined and the human-only alignment was no larger than the difference between the two human-only runs. In tiles that held no control read, the 95th percentile of the absolute difference in CpG methylation was 1.86, 0.93, and 0.32 percentage points for tiles of 10 kb, 100 kb, and 1 Mb, against 0.00, 0.06, and 0.05 points between the two human-only runs (upper 97.5% bootstrap limits 0.00, 0.07, and 0.05). The human-only alignment was therefore kept. The filtered alignment changed by 101,095 reads with the controls added and by 4,538 reads between the two human-only runs. Global CpG methylation was 72.97% in both human-only runs and 73.00% with the controls added. The aligner estimates fragment length from all reads of a batch, and lambda fragments widen that estimate, from a mean of 168.1 bp (SD 31.4) to 169.5 bp (SD 34.9). In the 94 tiles of 10 kb that held a control read in the first human-only run and met the coverage minimum in both, methylation averaged 1.45 points higher with the controls added, and in 246 tiles of 100 kb it averaged 0.25 points higher. The read counts, the tile table, and the totals are in [combined\_reference\_rerun\_reads.tsv](results/end-handling-public-sheared-controls/combined_reference_rerun_reads.tsv), [combined\_reference\_rerun\_tiles.tsv](results/end-handling-public-sheared-controls/combined_reference_rerun_tiles.tsv), and [combined\_reference\_rerun\_totals.tsv](results/end-handling-public-sheared-controls/combined_reference_rerun_totals.tsv). Earlier comparisons at 0.42% and 21% control reads, on untrimmed reads and without a repeat of the human-only alignment, are in [combined\_reference\_effect.tsv](results/end-handling-public-sheared-controls/combined_reference_effect.tsv).  


## Two groups per experiment

Differential methylation compares two groups. A design with more groups is run as pairwise experiments, and a continuous outcome has to be made binary or analyzed outside the pipeline.  


# Prior work

The pipeline assembles published tools, and its processing follows the NEB pipeline most closely. [Table 3](#tab-prior-work) sets it beside the pipelines in common use for EM-seq.  

<table id="tab-prior-work" border="2" cellspacing="0" cellpadding="6" rules="groups" frame="hsides">
<colgroup>
<col  class="org-left" />

<col  class="org-left" />

<col  class="org-left" />

<col  class="org-left" />
</colgroup>
<thead>
<tr>
<th scope="col" class="org-left">Pipeline</th>
<th scope="col" class="org-left">Trimming</th>
<th scope="col" class="org-left">Aligner and caller</th>
<th scope="col" class="org-left">Read ends at calling</th>
</tr>
</thead>
<tbody>
<tr>
<td class="org-left">This pipeline</td>
<td class="org-left">fastp, adapters only</td>
<td class="org-left">bwa-meth or BISCUIT, MethylDackel</td>
<td class="org-left">All positions counted</td>
</tr>

<tr>
<td class="org-left"><a href="https://github.com/nebiolabs/EM-seq">NEB EM-seq</a></td>
<td class="org-left">fastp, adapters only</td>
<td class="org-left">bwa-meth, MethylDackel</td>
<td class="org-left">Bases at the start of read 2 excluded</td>
</tr>

<tr>
<td class="org-left"><a href="https://github.com/nf-core/methylseq">nf-core/methylseq</a> (<code>--em_seq</code>)</td>
<td class="org-left">Trim Galore, 10 bases clipped at both ends of both mates</td>
<td class="org-left">Bismark, or bwa-meth with MethylDackel</td>
<td class="org-left">No exclusion with MethylDackel</td>
</tr>

<tr>
<td class="org-left"><a href="https://github.com/maxplanck-ie/snakepipes">snakePipes</a> WGBS</td>
<td class="org-left">fastp</td>
<td class="org-left">bwa-meth, MethylDackel</td>
<td class="org-left">MethylDackel's suggested bounds applied</td>
</tr>
</tbody>
</table>

*Table 3: Read-end handling, alignment, and calling in pipelines used for EM-seq.*

The pipeline differs from the NEB pipeline at read ends, where it counts all positions. The tools it calls are bwa-meth, BISCUIT (<a href="#citeproc_bib_item_14">Zhou et al. 2024</a>), MethylDackel, dupsifter, methylKit (<a href="#citeproc_bib_item_1">Akalin et al. 2012</a>), mosdepth (<a href="#citeproc_bib_item_11">Pedersen and Quinlan 2018</a>), and wgbstools (<a href="#citeproc_bib_item_8">Loyfer, Rosenski, and Kaplan 2026</a>).  


# Abbreviations

-   **BAM:** binary alignment map, the alignment file format
-   **cfDNA:** cell-free DNA
-   **EM-seq:** enzymatic methyl sequencing
-   **MAPQ:** mapping quality
-   **MHB:** methylation haplotype block
-   **NEB:** New England Biolabs
-   **TET2:** ten-eleven translocation methylcytosine dioxygenase 2
-   **TLEN:** the fragment length field of an alignment record
-   **UXM:** the deconvolution tool that estimates tissue-of-origin fractions from read-level methylation


# Glossary

-   **Conversion:** The enzymatic change of unmethylated cytosine to uracil, read as thymine. Under-conversion leaves an unmethylated cytosine reading as methylated.
-   **Fill-in:** The bases a polymerase adds at a recessed 3' end during end repair. They are made with unmethylated cytosine and read as unmethylated.
-   **M-bias:** Methylation tabulated by position along the read. A level that changes toward a read end marks a position-dependent artifact.
-   **Original top and original bottom strand:** The two strands of the input fragment. After conversion they are no longer complementary, and a pair is assigned to one of them by the orientation of read 1.
-   **Proper-pair flag:** The alignment flag an aligner sets when the two mates of a pair lie at an expected distance and orientation.
-   **Spike-in control:** DNA of known methylation added to a sample before library preparation. Lambda is unmethylated and pUC19 is methylated at CpG sites.
-   **Usable read:** A read that MethylDackel counts by default, with a mapping quality of 10 or more and without the secondary, supplementary, duplicate, or failed-quality-control flags.


# References

<div class="csl-bib-body">
  <div class="csl-entry"><a id="citeproc_bib_item_1"></a>Akalin, Altuna, Matthias Kormaksson, Sheng Li, Francine E Garrett-Bakelman, Maria E Figueroa, Ari Melnick, and Christopher E Mason. 2012. “methylKit: A Comprehensive R Package for the Analysis of Genome-Wide DNA Methylation Profiles.” <i>Genome Biology</i> 13 (10): R87. <a href="https://doi.org/10.1186/gb-2012-13-10-r87">https://doi.org/10.1186/gb-2012-13-10-r87</a>.</div>
  <div class="csl-entry"><a id="citeproc_bib_item_2"></a>Chauhan, Pradeep S., Irfan Alahi, Savar Sinha, Elisa M. Ledet, Ryan Mueller, Jessica Linford, Alexander L. Shiang, et al. 2024. “Genomic and Epigenomic Analysis of Plasma Cell-Free Dna Identifies Stemness Features Associated with Worse Survival in Lethal Prostate Cancer.” <i>Clinical Cancer Research</i>, August. <a href="https://doi.org/10.1158/1078-0432.ccr-24-1658">https://doi.org/10.1158/1078-0432.ccr-24-1658</a>.</div>
  <div class="csl-entry"><a id="citeproc_bib_item_3"></a>Chen, Shifu, Yanqing Zhou, Yaru Chen, and Jia Gu. 2018. “Fastp: An Ultra-Fast All-in-One FASTQ Preprocessor.” <i>Bioinformatics</i> 34 (17): i884–90. <a href="https://doi.org/10.1093/bioinformatics/bty560">https://doi.org/10.1093/bioinformatics/bty560</a>.</div>
  <div class="csl-entry"><a id="citeproc_bib_item_4"></a>Guo, Shicheng, Dinh Diep, Nongluk Plongthongkum, Ho-Lim Fung, Kang Zhang, and Kun Zhang. 2017. “Identification of Methylation Haplotype Blocks Aids in Deconvolution of Heterogeneous Tissue Samples and Tumor Tissue-of-Origin Mapping from Plasma DNA.” <i>Nature Genetics</i> 49 (4): 635–42. <a href="https://doi.org/10.1038/ng.3805">https://doi.org/10.1038/ng.3805</a>.</div>
  <div class="csl-entry"><a id="citeproc_bib_item_5"></a>Hansen, Kasper D, Benjamin Langmead, and Rafael A Irizarry. 2012. “BSmooth: From Whole Genome Bisulfite Sequencing Reads to Differentially Methylated Regions.” <i>Genome Biology</i> 13 (10): R83. <a href="https://doi.org/10.1186/gb-2012-13-10-r83">https://doi.org/10.1186/gb-2012-13-10-r83</a>.</div>
  <div class="csl-entry"><a id="citeproc_bib_item_6"></a>Li, Heng. 2011. “A Statistical Framework for SNP Calling, Mutation Discovery, Association Mapping and Population Genetical Parameter Estimation from Sequencing Data.” <i>Bioinformatics</i> 27 (21): 2987–93. <a href="https://doi.org/10.1093/bioinformatics/btr509">https://doi.org/10.1093/bioinformatics/btr509</a>.</div>
  <div class="csl-entry"><a id="citeproc_bib_item_7"></a>Loyfer, Netanel, Judith Magenheim, Ayelet Peretz, Gordon Cann, Joerg Bredno, Agnes Klochendler, Ilana Fox-Fisher, et al. 2023. “A Dna Methylation Atlas of Normal Human Cell Types.” <i>Nature</i> 613 (7943): 355–64. <a href="https://doi.org/10.1038/s41586-022-05580-6">https://doi.org/10.1038/s41586-022-05580-6</a>.</div>
  <div class="csl-entry"><a id="citeproc_bib_item_8"></a>Loyfer, Netanel, Jonathan Rosenski, and Tommy Kaplan. 2026. “Wgbstools : a Computational Suite for Dna Methylation Sequencing Data Analysis.” <i>Life Science Alliance</i> 9 (4): e202503514. <a href="https://doi.org/10.26508/lsa.202503514">https://doi.org/10.26508/lsa.202503514</a>.</div>
  <div class="csl-entry"><a id="citeproc_bib_item_9"></a>Mölder, Felix, Kim Philipp Jablonski, Brice Letcher, Michael B. Hall, Christopher H. Tomkins-Tinch, Vanessa Sochat, Jan Forster, et al. 2021. “Sustainable Data Analysis with Snakemake.” <i>F1000research</i> 10 (April): 33. <a href="https://doi.org/10.12688/f1000research.29032.2">https://doi.org/10.12688/f1000research.29032.2</a>.</div>
  <div class="csl-entry"><a id="citeproc_bib_item_10"></a>New England Biolabs. 2023. “Nebnext Enzymatic Methyl-Seq Kit E7120 Manual.” <a href="https://www.neb.com/en-us/-/media/nebus/files/manuals/manuale7120.pdf?rev=8572f755e2964742bb5af7532adef458&hash=59A7A19B73DD2E1B07B17A9F34901BC6">https://www.neb.com/en-us/-/media/nebus/files/manuals/manuale7120.pdf?rev=8572f755e2964742bb5af7532adef458&#38;hash=59A7A19B73DD2E1B07B17A9F34901BC6</a>.</div>
  <div class="csl-entry"><a id="citeproc_bib_item_11"></a>Pedersen, Brent S., and Aaron R. Quinlan. 2018. “Mosdepth: Quick Coverage Calculation for Genomes and Exomes.” <i>Bioinformatics</i> 34 (5): 867–68. <a href="https://doi.org/10.1093/bioinformatics/btx699">https://doi.org/10.1093/bioinformatics/btx699</a>.</div>
  <div class="csl-entry"><a id="citeproc_bib_item_12"></a>Vaisvila, Romualdas, V.K. Chaithanya Ponnaluri, Zhiyi Sun, Bradley W. Langhorst, Lana Saleh, Shengxi Guan, Nan Dai, et al. 2021. “Enzymatic Methyl Sequencing Detects DNA Methylation at Single-Base Resolution from Picograms of DNA.” <i>Genome Research</i> 31 (7): 1280–89. <a href="https://doi.org/10.1101/gr.266551.120">https://doi.org/10.1101/gr.266551.120</a>.</div>
  <div class="csl-entry"><a id="citeproc_bib_item_13"></a>Wang, Rui, Emily G. Hamilton, Diego Almanza, Rene Bonilla, Takeshi Sugio, Angela Hui, Feng Tian, et al. 2026. “Enhanced Cfdna Methylation Profiling by Detection and Correction of Jagged Ends.” <i>Nature Methods</i>, October. <a href="https://doi.org/10.1038/s41592-026-03278-5">https://doi.org/10.1038/s41592-026-03278-5</a>.</div>
  <div class="csl-entry"><a id="citeproc_bib_item_14"></a>Zhou, Wanding, Benjamin K Johnson, Jacob Morrison, Ian Beddows, James Eapen, Efrat Katsman, Ayush Semwal, et al. 2024. “Biscuit: An Efficient, Standards-Compliant Tool Suite for Simultaneous Genetic and Epigenetic Inference in Bulk and Single-Cell Studies.” <i>Nucleic Acids Research</i> 52 (6): e32. <a href="https://doi.org/10.1093/nar/gkae097">https://doi.org/10.1093/nar/gkae097</a>.</div>
</div>

