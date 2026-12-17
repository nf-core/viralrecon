# Introduction

This document describes the output produced by the pipeline. Most of the plots are taken from the MultiQC report, which summarises results at the end of the pipeline.

The directories listed below will be created in the results directory after the pipeline has finished. All paths are relative to the top-level results directory.

# Illumina: Pipeline overview

- [Illumina: Pipeline overview](#illumina-pipeline-overview)
  - [Illumina: Preprocessing](#illumina-preprocessing)
    - [cat](#cat)
    - [FastQC](#fastqc)
    - [fastp](#fastp)
    - [Kraken 2](#kraken-2)
  - [Illumina: Variant calling](#illumina-variant-calling)
    - [Bowtie 2](#bowtie-2)
    - [SAMtools](#samtools)
    - [iVar trim](#ivar-trim)
    - [picard MarkDuplicates](#picard-markduplicates)
    - [picard CollectMultipleMetrics](#picard-collectmultiplemetrics)
    - [mosdepth](#mosdepth)
    - [Freyja](#freyja)
    - [iVar variants](#ivar-variants)
    - [BCFTools call](#bcftools-call)
    - [LoFreq](#lofreq)
    - [SnpEff and SnpSift](#snpeff-and-snpsift)
    - [iVar consensus](#ivar-consensus)
    - [BCFTools and BEDTools](#bcftools-and-bedtools)
    - [QUAST](#quast)
    - [Pangolin](#pangolin)
    - [Nextclade](#nextclade)
    - [Variants long table](#variants-long-table)
  - [Illumina: De novo assembly](#illumina-de-novo-assembly)
    - [Cutadapt](#cutadapt)
    - [SPAdes](#spades)
    - [Unicycler](#unicycler)
    - [minia](#minia)
    - [BLAST](#blast)
    - [ABACAS](#abacas)
    - [PlasmidID](#plasmidid)
    - [Assembly QUAST](#assembly-quast)
  - [Illumina: HIV resistance detection](#illumina-hiv-resistance-detection)
    - [sierra-local](#sierra-local)
    - [Liftoff](#liftoff)
    - [CodFreq](#codfreq)
    - [Custom HIV Resistance Reports](#custom-hiv-resistance-reports)
  - [Illumina: Workflow reporting and genomes](#illumina-workflow-reporting-and-genomes)
    - [MultiQC](#multiqc)
    - [Reference genome files](#reference-genome-files)
- [Pipeline information](#pipeline-information)

## Illumina: Preprocessing

### cat

<details markdown="1">
<summary>Output files</summary>

- `fastq/`
  - `*.merged.fastq.gz`: These files are not saved by default but can be via a custom config file such as the one below.

```nextflow
params {
    modules {
        'illumina_cat_fastq' {
            publish_files = null
        }
    }
}
```

</details>

If multiple libraries/runs have been provided for the same sample in the input samplesheet (e.g. to increase sequencing depth) then these will be merged at the very beginning of the pipeline in order to have consistent sample naming throughout the pipeline. Please refer to the [usage documentation](https://nf-co.re/viralrecon/usage#illumina-samplesheet-format) to see how to specify these samples in the input samplesheet.

### FastQC

<details markdown="1">
<summary>Output files</summary>

- `fastqc/raw/`
  - `*_fastqc.html`: FastQC report containing quality metrics.
  - `*_fastqc.zip`: Zip archive containing the FastQC report, tab-delimited data file and plot images.

**NB:** The FastQC plots in this directory are generated relative to the raw, input reads. They may contain adapter sequence and regions of low quality. To see how your reads look after trimming please refer to the FastQC reports in the `fastqc/trim/` directory.

</details>

[FastQC](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/) gives general quality metrics about your sequenced reads. It provides information about the quality score distribution across your reads, per base sequence content (%A/T/G/C), adapter contamination and overrepresented sequences. For further reading and documentation see the [FastQC help pages](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/Help/).

![MultiQC - FastQC per base sequence plot](images/mqc_fastqc_plot.png)

### fastp

<details markdown="1">
<summary>Output files</summary>

- `fastp/`
  - `*.fastp.html`: Trimming report in html format.
  - `*.fastp.json`: Trimming report in json format.
- `fastp/log/`
  - `*.fastp.log`: Trimming log file.
- `fastqc/trim/`
  - `*_fastqc.html`: FastQC report of the trimmed reads.
  - `*_fastqc.zip`: Zip archive containing the FastQC report, tab-delimited data file and plot images.

</details>

[fastp](https://github.com/OpenGene/fastp) is a tool designed to provide fast, all-in-one preprocessing for FastQ files. It has been developed in C++ with multithreading support to achieve higher performance. fastp is used in this pipeline for standard adapter trimming and quality filtering.

![MultiQC - fastp filtered reads plot](images/mqc_fastp_plot.png)

### Kraken 2

<details markdown="1">
<summary>Output files</summary>

- `kraken2/`
  - `*.kraken2.report.txt`: Kraken 2 taxonomic report. See [here](https://ccb.jhu.edu/software/kraken2/index.shtml?t=manual#sample-report-output-format) for a detailed description of the format.

</details>

[Kraken 2](https://ccb.jhu.edu/software/kraken2/index.shtml?t=manual) is a sequence classifier that assigns taxonomic labels to DNA sequences. Kraken 2 examines the k-mers within a query sequence and uses the information within those k-mers to query a database. That database maps k-mers to the lowest common ancestor (LCA) of all genomes known to contain a given k-mer.

We use a Kraken 2 database in this workflow to filter out reads specific to the host genome before performing the _de novo_ assembly steps in the pipeline. This filtering is not performed in the variant calling arm of the pipeline by default but Kraken 2 is still run to obtain an estimate of host reads, however, the filtering can be amended via the `--kraken2_variants_host_filter` parameter.

![MultiQC - Kraken 2 classification plot](images/mqc_kraken2_plot.png)

## Illumina: Variant calling

A file called `summary_variants_metrics_mqc.csv` containing a selection of read alignment and variant calling metrics will be saved in the `multiqc/` results directory. The same metrics will also be added to the top of the MultiQC report.

### Bowtie 2

<details markdown="1">
<summary>Output files</summary>

- `variants/bowtie2/log/`
  - `*.bowtie2.log`: Bowtie 2 mapping log file.

</details>

[Bowtie 2](http://bio-bwa.sourceforge.net/) is an ultrafast and memory-efficient tool for aligning sequencing reads to long reference sequences. Bowtie 2 supports gapped, local, and paired-end alignment modes.

![MultiQC - Bowtie2 alignment score plot](images/mqc_bowtie2_plot.png)

### SAMtools

<details markdown="1">
<summary>Output files</summary>

- `variants/bowtie2/`
  - `<SAMPLE>.sorted.bam`: Coordinate sorted BAM file containing read alignment information.
  - `<SAMPLE>.sorted.bam.bai`: Index file for coordinate sorted BAM file.
- `variants/bowtie2/samtools_stats/`
  - SAMtools `<SAMPLE>.sorted.bam.flagstat`, `<SAMPLE>.sorted.bam.idxstats` and `<SAMPLE>.sorted.bam.stats` files generated from the alignment files.

</details>

Bowtie 2 BAM files are further processed with [SAMtools](http://samtools.sourceforge.net/) to sort them by coordinate, for indexing, as well as to generate read mapping statistics.

![MultiQC - SAMtools alignment scores plot](images/mqc_samtools_stats_plot.png)

### iVar trim

<details markdown="1">
<summary>Output files</summary>

- `variants/bowtie2/`
  - `*.ivar_trim.sorted.bam`: Coordinate sorted BAM file after primer trimming.
  - `*.ivar_trim.sorted.bam.bai`: Index file for coordinate sorted BAM file after primer trimming.
- `variants/bowtie2/samtools_stats/`
  - SAMtools `*.ivar_trim.sorted.bam.flagstat`, `*.ivar_trim.sorted.bam.idxstats` and `*.ivar_trim.sorted.bam.stats` files generated from the primer trimmed alignment files.
- `variants/bowtie2/log/`
  - `*.ivar_trim.ivar.log`: iVar trim log file obtained from stdout.

</details>

If the `--trim_primers true` parameter is provided then [iVar](http://gensoft.pasteur.fr/docs/ivar/1.0/manualpage.html) is used to trim amplicon primer sequences from the aligned reads. iVar uses the primer positions supplied in `--primer_bed` to soft clip primer sequences from a coordinate sorted BAM file.

### picard MarkDuplicates

<details markdown="1">
<summary>Output files</summary>

- `variants/bowtie2/`
  - `*.markduplicates.sorted.bam`: Coordinate sorted BAM file after duplicate marking.
  - `*.markduplicates.sorted.bam.bai`: Index file for coordinate sorted BAM file after duplicate marking.
- `variants/bowtie2/samtools_stats/`
  - SAMtools `*.markduplicates.sorted.bam.flagstat`, `*.markduplicates.sorted.bam.idxstats` and `*.markduplicates.sorted.bam.stats` files generated from the duplicate marked alignment files.
- `variants/bowtie2/picard_metrics/`
  - `*.markduplicates.sorted.MarkDuplicates.metrics.txt`: Metrics file from MarkDuplicates.

</details>

Unless you are using [UMIs](https://emea.illumina.com/science/sequencing-method-explorer/kits-and-arrays/umi.html) it is not possible to establish whether the fragments you have sequenced from your sample were derived via true biological duplication (i.e. sequencing independent template fragments) or as a result of PCR biases introduced during the library preparation. [picard MarkDuplicates](https://gatk.broadinstitute.org/hc/en-us/articles/360037052812-MarkDuplicates-Picard-) isn't run by default because you anticipate high levels of duplication with viral data due to the size of the genome, however, you can activate it by adding `--skip_markduplicates false` to the command you use to run the pipeline. This will only _mark_ the duplicate reads identified amongst the alignments to allow you to guage the overall level of duplication in your samples. You can also choose to remove any reads identified as duplicates via the `--filter_duplicates` parameter.

![MultiQC - Picard MarkDuplicates metrics plot](images/mqc_picard_duplicates_plot.png)

### picard CollectMultipleMetrics

<details markdown="1">
<summary>Output files</summary>

- `variants/bowtie2/picard_metrics/`
  - `*.CollectMultipleMetrics.*`: Alignment QC files from picard CollectMultipleMetrics in `*_metrics` textual format.
- `variants/bowtie2/picard_metrics/pdf/`
  - `*.pdf` plots for metrics obtained from CollectMultipleMetrics.

</details>

[picard-tools](https://broadinstitute.github.io/picard/command-line-overview.html) is a set of command-line tools for manipulating high-throughput sequencing data. We use picard-tools in this pipeline to obtain mapping and coverage metrics.

![MultiQC - Picard insert size plot](images/mqc_picard_insert_size_plot.png)

### mosdepth

<details markdown="1">
<summary>Output files</summary>

- `variants/bowtie2/mosdepth/genome/`
  - `all_samples.mosdepth.coverage.tsv`: File aggregating genome-wide coverage values across all samples used for plotting.
  - `*.mosdepth.coverage.pdf`: Whole-genome coverage plot.
  - `*.mosdepth.coverage.tsv`: File containing coverage values for the above plot.
  - `*.mosdepth.summary.txt`: Summary metrics including mean, min and max coverage values.
- `variants/bowtie2/mosdepth/amplicon/`
  - `all_samples.mosdepth.coverage.tsv`: File aggregating per-amplicon coverage values across all samples used for plotting.
  - `all_samples.mosdepth.heatmap.pdf`: Heatmap showing per-amplicon coverage across all samples.
  - `*.mosdepth.coverage.pdf`: Bar plot showing per-amplicon coverage for an individual sample.
  - `*.mosdepth.coverage.tsv`: File containing per-amplicon coverage values for the above plot.
  - `*.mosdepth.summary.txt`: Summary metrics including mean, min and max coverage values.

</details>

[mosdepth](mosdepth) is a fast BAM/CRAM depth calculation for WGS, exome, or targeted sequencing. mosdepth is used in this pipeline to obtain genome-wide coverage values in 200bp windows and for `--trim_primers true` to obtain amplicon/region-specific coverage metrics. The results are then either rendered in MultiQC (genome-wide coverage) or are plotted using custom `R` scripts.

![R - Samples amplicon coverage heatmap ](images/r_amplicon_heatmap.png)

![R - Sample genome-wide coverage plot](images/r_genome_coverage.png)

<p align="center"><img src="images/r_amplicon_barplot.png" alt="R - Sample per-amplicon coverage plot"></p>

### Freyja

<details markdown="1">
<summary>Output files</summary>

- `variants/freyja/demix`
  - `*.tsv`: Analysis results including the lineages present, their corresponding abundances, and summarization by constellation
- `variants/freyja/SARS-CoV-2`
  - `.json`: dataset containing lineage metadata that correspond to barcodes.
  - `.yml`: dataset containing the lineage topology.
  - `barcodes.feather`: dataset containing lineage defining barcodes.
- `variants/freyja/variants`
  - `*.variants.tsv`: Analysis results including identified variants in a gff-like format
  - `*.depth.tsv`: Analysis results including the depth of the identified variants
- `variants/freyja/bootstrap`
  - `*lineages.csv` Analysis results including lineages present and their corresponding abundances with variation identified through bootstrapping
  - `*summarized.csv`Analysis results including lineages present but summarized by constellation and their corresponding abundances with variation identified through bootstrapping

</details>

[Freyja](https://github.com/andersen-lab/Freyja) is a tool to recover relative lineage abundances from mixed SARS-CoV-2 samples from a sequencing dataset (BAM aligned to the Hu-1 reference). The method uses lineage-determining mutational "barcodes" derived from the [UShER](https://usher-wiki.readthedocs.io/en/latest/#) global phylogenetic tree as a basis set to solve the constrained (unit sum, non-negative) de-mixing problem.

<p align="center"><img src="images/freyja_screenshot.png" alt="Freyja screenshot"></p>

### iVar variants

<details markdown="1">
<summary>Output files</summary>

- `variants/ivar/`
  - `*.tsv`: Original iVar variants in TSV format.
  - `*.vcf.gz`: iVar variants in VCF format. Converted using custom `ivar_variants_to_vcf.py` python script.
  - `*.vcf.gz.tbi`: iVar variants VCF index file.
- `variants/ivar/log/`
  - `*.variant_counts.log`: Counts for type of variants called by iVar.
- `variants/ivar/bcftools_stats/`
  - `*.bcftools_stats.txt`: Statistics and counts obtained from iVar variants VCF file.

</details>

[iVar](https://github.com/andersen-lab/ivar/blob/master/docs/MANUAL.md) is a computational package that contains functions broadly useful for viral amplicon-based sequencing. We use iVar in this pipeline to [trim primer sequences](#ivar-trim) for amplicon input data as well as to call variants.

iVar outputs a tsv format which is not compatible with downstream analysis such as annotation using SnpEff. Moreover some issues need to be addressed such as [strand-bias filtering](https://github.com/andersen-lab/ivar/issues/5) and [the consecutive reporting of variants belonging to the same codon](https://github.com/andersen-lab/ivar/issues/92). This pipeline uses a custom Python script [ivar_variants_to_vcf.py](https://github.com/nf-core/viralrecon/blob/master/bin/ivar_variants_to_vcf.py) to convert the default iVar output to VCF whilst also addressing both of these issues.

![MultiQC - iVar variants called plot](images/mqc_ivar_variants_plot.png)

### BCFTools call

<details markdown="1">
<summary>Output files</summary>

- `variants/bcftools/`
  - `*.vcf.gz`: Variants VCF file.
  - `*.vcf.gz.tbi`: Variants VCF index file.
- `variants/bcftools/bcftools_stats/`
  - `*.bcftools_stats.txt`: Statistics and counts obtained from VCF file.

</details>

[BCFtools](http://samtools.github.io/bcftools/bcftools.html) can be used to call variants directly from BAM alignment files. It is a set of utilities that manipulate variant calls in [VCF](https://vcftools.github.io/specs.html) and its binary counterpart BCF format. BCFTools is used in the variant calling and consensus genome generation steps of this pipeline and also to obtain basic statistics from the VCF output.

![MultiQC - BCFTools variant counts](images/mqc_bcftools_stats_plot.png)

### LoFreq

<details markdown="1">
<summary>Output files</summary>

- `variants/lofreq/`
  - `*.vcf.gz`: Variants VCF file.
  - `*.vcf.gz.tbi`: Variants VCF index file.
  - `variants_long_table.csv`: Combined annotated variant table across samples.
- `variants/lofreq/bcftools_stats/`
  - `*.bcftools_stats.txt`: Statistics and counts obtained from VCF file.

</details>
[LoFreq](https://github.com/CSB5/lofreq) is a fast and sensitive variant caller for detecting single nucleotide variants (SNVs) and indels from next-generation sequencing data.

The configured LoFreq calling thresholds are minimum base quality 20 for both reference and alternate bases (`-q 20 -Q 20`) and minimum coverage `params.min_depth_variants`. The additional variant filter requires `params.min_allele_freq_variants`; BCFtools consensus generation selects `INFO/AF >= 0.75`.

In the long table, `DP` and `AF` are taken directly from LoFreq's `INFO/DP` and `INFO/AF`, preserving the reported AF precision. `REF_DP` and `ALT_DP` are the sums of the reference and alternate strand counts in `INFO/DP4`.

### SnpEff and SnpSift

<details markdown="1">
<summary>Output files</summary>

- `variants/<CALLER>/snpeff/`
  - `*.snpeff.csv`: Variant annotation csv file.
  - `*.snpeff.genes.txt`: Gene table for annotated variants.
  - `*.snpeff.summary.html`: Summary html file for variants.
  - `*.snpeff.vcf.gz`: VCF file with variant annotations.
  - `*.snpeff.vcf.gz.tbi`: Index for VCF file with variant annotations.
  - `*.snpsift.txt`: SnpSift summary table.
- `variants/<CALLER>/snpeff/bcftools_stats/`
  - `*.bcftools_stats.txt`: Statistics and counts obtained from VCF file.

**NB:** The value of `<CALLER>` in the output directory name above is determined by the `--variant_caller` parameter (Default: `ivar` for `--trim_primers true` and `bcftools` for `--trim_primers false`).

</details>

[SnpEff](http://snpeff.sourceforge.net/SnpEff.html) is a genetic variant annotation and functional effect prediction toolbox. It annotates and predicts the effects of genetic variants on genes and proteins (such as amino acid changes).

[SnpSift](http://snpeff.sourceforge.net/SnpSift.html) annotates genomic variants using databases, filters, and manipulates genomic annotated variants. After annotation with SnpEff, you can use SnpSift to help filter large genomic datasets in order to find the most significant variants.

![MultiQC - SnpEff annotation counts](images/mqc_snpeff_plot.png)

### iVar consensus

<details markdown="1">
<summary>Output files</summary>

- `variants/<CALLER>/consensus/ivar/`
  - `*.consensus.fa`: Consensus Fasta file generated by iVar.
  - `*.consensus.qual.txt`: File with the average quality of each base in the consensus sequence.
- `variants/<CALLER>/consensus/ivar/base_qc/`
  - `*.ACTG_density.pdf`: Plot showing density of ACGT bases within the consensus sequence.
  - `*.base_counts.pdf`: Plot showing frequency and percentages of all bases in consensus sequence.
  - `*.base_counts.tsv`: File containing frequency and percentages of all bases in consensus sequence.
  - `*.N_density.pdf`: Plot showing density of N bases within the consensus sequence.
  - `*.N_run.tsv`: File containing start positions and width of N bases in consensus sequence.

**NB:** The value of `<CALLER>` in the output directory name above is determined by the `--variant_caller` parameter (Default: `ivar` for `--trim_primers true` and `bcftools` for `--trim_primers false`).

</details>

As described in the [iVar variants](#ivar-variants) section, iVar can be used in this pipeline to call variants and for the consensus sequence generation.

### BCFTools and BEDTools

<details markdown="1">
<summary>Output files</summary>

- `variants/<CALLER>/consensus/bcftools/`
  - `*.consensus.fa`: Consensus fasta file generated by integrating the high allele-frequency variants called by iVar, BCFTools or LoFreq into the reference genome.
  - `*.filtered.vcf.gz`: VCF file containing high allele-frequency variants (default: `>= 0.75`) that were integrated into the consensus sequence.
  - `*.filtered.vcf.gz.tbi`: Variants VCF index file for high allele frequency variants.
- `variants/<CALLER>/consensus/bcftools/base_qc/`
  - `*.ACTG_density.pdf`: Plot showing density of ACGT bases within the consensus sequence.
  - `*.base_counts.pdf`: Plot showing frequency and percentages of all bases in consensus sequence.
  - `*.base_counts.tsv`: File containing frequency and percentages of all bases in consensus sequence.
  - `*.N_density.pdf`: Plot showing density of N bases within the consensus sequence.
  - `*.N_run.tsv`: File containing start positions and width of N bases in consensus sequence.

**NB:** The value of `<CALLER>` in the output directory name above is determined by the `--variant_caller` parameter (Default: `ivar` for `--trim_primers true` and `bcftools` for `--trim_primers false`).

</details>

[BCFTools](http://samtools.github.io/bcftools/bcftools.html) is used in the variant calling and _de novo_ assembly steps of this pipeline to obtain basic statistics from the VCF output. It can also be used to generate a consensus sequence by integrating variant calls into the reference genome. In this pipeline, we use `samtools mpileup` to create a mask using low coverage positions, and `bedtools maskfasta` to mask the genome sequences based on these intervals. Finally, `bcftools consensus` is used to generate the consensus by projecting the high allele frequency variants onto the masked genome reference sequence.

### QUAST

<details markdown="1">
<summary>Output files</summary>

- `variants/<VARIANT_CALLER>/consensus/<CONSENSUS_CALLER>/quast.consensus/`
  - `report.html`: Results report in HTML format. Also available in various other file formats i.e. `report.pdf`, `report.tex`, `report.tsv` and `report.txt`.

**NB:** The value of `<VARIANT_CALLER>` in the output directory name above is determined by the `--variant_caller` parameter (Default: `ivar` for `--trim_primers true` and `bcftools` for `--trim_primers false`).
**NB:** The value of `<CONSENSUS_CALLER>` in the output directory name above is determined by the `--consensus_caller` parameter (Default: `ivar` for `--trim_primers true` and `bcftools` for `--trim_primers false`).

</details>

[QUAST](http://bioinf.spbau.ru/quast) is used to generate a single report with which to evaluate the quality of the consensus sequence across all of the samples provided to the pipeline. The HTML results can be opened within any browser (we recommend using Google Chrome). Please see the [QUAST output docs](http://quast.sourceforge.net/docs/manual.html#sec3) for more detailed information regarding the output files.

### Pangolin

<details markdown="1">
<summary>Output files</summary>

- `variants/<VARIANT_CALLER>/consensus/<CONSENSUS_CALLER>/pangolin/`
  - `*.pangolin.csv`: Lineage analysis results from Pangolin.
  - `pangolin_db`: When `pango_database` is not provided, pangolin will attempt to auto-update its database before running the pipeline. The used database is stored in this folder and may be useful for replication. Can be given as `pango_database` input directory.

**NB:** The value of `<VARIANT_CALLER>` in the output directory name above is determined by the `--variant_caller` parameter (Default: `ivar` for `--trim_primers true` and `bcftools` for `--trim_primers false`).
**NB:** The value of `<CONSENSUS_CALLER>` in the output directory name above is determined by the `--consensus_caller` parameter (Default: `ivar` for `--trim_primers true` and `bcftools` for `--trim_primers false`).

</details>

Phylogenetic Assignment of Named Global Outbreak LINeages ([Pangolin](https://github.com/cov-lineages/pangolin)) has been used extensively during the COVID-19 pandemic in order to to assign lineages to SARS-CoV-2 genome sequenced samples. A [web application](https://pangolin.cog-uk.io/) also exists that allows users to upload genome sequences via a web browser to assign lineages to genome sequences of SARS-CoV-2, view descriptive characteristics of the assigned lineage(s), view the placement of the lineage in a phylogeny of global samples, and view the temporal and geographic distribution of the assigned lineage(s).

### Nextclade

<details markdown="1">
<summary>Output files</summary>

- `variants/<VARIANT_CALLER>/consensus/<CONSENSUS_CALLER>/nextclade/`
  - `*.csv`: Analysis results from Nextclade containing genome clade assignment, mutation calling and sequence quality checks.

**NB:** The value of `<VARIANT_CALLER>` in the output directory name above is determined by the `--variant_caller` parameter (Default: `ivar` for `--trim_primers true` and `bcftools` for `--trim_primers false`).
**NB:** The value of `<CONSENSUS_CALLER>` in the output directory name above is determined by the `--consensus_caller` parameter (Default: `ivar` for `--trim_primers true` and `bcftools` for `--trim_primers false`).

</details>

[Nextclade](https://github.com/nextstrain/nextclade) performs viral genome clade assignment, mutation calling and sequence quality checks for the consensus sequences generated in this pipeline. Similar to Pangolin, it has been used extensively during the COVID-19 pandemic. A [web application](https://clades.nextstrain.org/) also exists that allows users to upload genome sequences via a web browser.

### Variants long table

<details markdown="1">
<summary>Output files</summary>

- `variants/<VARIANT_CALLER>/`
  - `variants_long_table.csv`: Long format table collating per-sample information for individual variants, functional effect prediction and lineage analysis.
  - `additional_annotation/additional_variants_long_table.csv`: Long format table similar to `variants_long_table.csv` for additional annotation file with overlapping annotation features.

**NB:** The value of `<VARIANT_CALLER>` in the output directory name above is determined by the `--variant_caller` parameter (Default: `ivar` for `--trim_primers true` and `bcftools` for `--trim_primers false`).

</details>

Create variants long format table collating per-sample information for individual variants ([`BCFTools`](http://samtools.github.io/bcftools/bcftools.html)), functional effect prediction ([`SnpSift`](http://snpeff.sourceforge.net/SnpSift.html)) and lineage analysis ([`Pangolin`](https://github.com/cov-lineages/pangolin)). The variants used for this table are the ones passing variant caller filters (`variants/<VARIANT_CALLER>/*.vcf.gz`):

- For ivar by default filters are:
  - Allele frequency threshold >= 0.25 (`--min_allele_freq_variants`)
  - Minimum quality score threshold = 20 (30 for HIV, i.e. `--genome codfreq`, `--genome 'NC_001802.1'` or `--perform_hiv_resistance`)
  - Minimum position depth = 10 (`--min_depth_variants`)
  - If `--trim_primers false`, strand bias filter also is applied in `ivar_variants_to_vcf.py`
- For bcftools default filters are:
  - Minimum quality score threshold = 20
  - Minimum position depth = 10 (`--min_depth_variants`)
- For lofreq, the pipeline retains LoFreq's default filters and additionally requires allele frequency >= 0.25. See [LoFreq](#lofreq) for the original and filtered VCF outputs and the interpretation of depth and allele frequency.

To filter variants included in the consensus genome from the variants long table file, the following filters should be applied:

- AF >= 0.75

Additionally, to filter variants included in the consensus genome that are missense variants from the variants long table file, the following filters should be applied:

- AF >= 0.75
- EFFECT == missense_variant

The more pertinent variant information is summarised in this table to make it easier for researchers to assess the impact of variants found amongst the sequenced sample(s). An example of the fields included in the table are shown below:

```bash
SAMPLE,CHROM,POS,REF,ALT,FILTER,DP,REF_DP,ALT_DP,AF,GENE,EFFECT,HGVS_C,HGVS_P,HGVS_P_1LETTER,CALLER,LINEAGE
SAMPLE1_PE,MN908947.3,241,C,T,PASS,489,4,483,0.99,orf1ab,upstream_gene_variant,c.-25C>T,.,.,ivar,B.1
SAMPLE1_PE,MN908947.3,1875,C,T,PASS,92,62,29,0.32,orf1ab,missense_variant,c.1610C>T,p.Ala537Val,p.A537V,ivar,B.1
SAMPLE1_PE,MN908947.3,3037,C,T,PASS,213,0,213,1.0,orf1ab,synonymous_variant,c.2772C>T,p.Phe924Phe,p.F924F,ivar,B.1
SAMPLE1_PE,MN908947.3,11719,G,A,PASS,195,9,186,0.95,orf1ab,synonymous_variant,c.11454G>A,p.Gln3818Gln,p.Q3818Q,ivar,B.1
```

Table columns:

- SAMPLE: sample name
- CHROM: Reference/fragment ID
- POS: Position of the variant respect to the reference genome
- REF: Reference allele
- ALT: Alternative allele
- FILTER: Column indicating if the variant passed the filters. If PASS the variant passed all the filters. If not, the name of the filter that wasn't passed will appear.
- DP: Position read depth
- REF_DP: Reference allele depth
- ALT_DP: Alternative allele depth
- AF: Alternative allele frequency
- GENE: Gene name in annotation file​
- EFFECT: Effect of the variant
- HGVS_C: Position annotation at CDS level
- HGVS_P: Position annotation at protein level
- HGVS_P_1LETTER: Position annotation at protein level with the aminoacid annotation in 1 letter format
- Caller: Variant caller used​​

## Illumina: De novo assembly

A file called `summary_assembly_metrics_mqc.csv` containing a selection of read alignment and _de novo_ assembly related metrics will be saved in the `multiqc/` results directory. The same metrics will also be added to the top of the MultiQC report.

### Cutadapt

<details markdown="1">
<summary>Output files</summary>

- `assembly/cutadapt/log/`
  - `*.cutadapt.log`: Cutadapt log file generated from stdout.
- `assembly/cutadapt/fastqc/`
  - `*_fastqc.html`: FastQC report of the trimmed reads.
  - `*_fastqc.zip`: Zip archive containing the FastQC report.

</details>

In the variant calling branch of the pipeline we are using [iVar trim](#ivar-trim) to remove primer sequences from the aligned BAM files for amplicon data. Since in the _de novo_ assembly branch we don't align the reads, we use [Cutadapt](https://cutadapt.readthedocs.io/en/stable/guide.html) as an alternative option to remove and clean the primer sequences directly from FastQ files.

![MultiQC - Cutadapt filtered reads plot](images/mqc_cutadapt_plot.png)

### SPAdes

<details markdown="1">
<summary>Output files</summary>

- `assembly/spades/<SPADES_MODE>/`
  - `*.scaffolds.fa.gz`: SPAdes scaffold assembly.
  - `*.contigs.fa.gz`: SPAdes assembly contigs.
  - `*.assembly.gfa.gz`: SPAdes assembly graph in [GFA](https://github.com/GFA-spec/GFA-spec/blob/master/GFA1.md) format.
- `assembly/spades/<SPADES_MODE>/bandage/`
  - `*.png`: Bandage visualisation for SPAdes assembly graph in PNG format.
  - `*.svg`: Bandage visualisation for SPAdes assembly graph in SVG format.

**NB:** The value of `<SPADES_MODE>` in the output directory name above is determined by the `--spades_mode` parameter (Default: 'rnaviral').

</details>

[SPAdes](http://cab.spbu.ru/software/spades/) is an assembly toolkit containing various assembly pipelines. Generically speaking, SPAdes is one of the most popular de Bruijn graph-based assembly algorithms used for bacterial/viral genome reconstruction.

[Bandage](https://rrwick.github.io/Bandage/) is a program for visualising _de novo_ assembly graphs. By displaying connections which are not present in the contigs file, Bandage opens up new possibilities for analysing _de novo_ assemblies.

### Unicycler

<details markdown="1">
<summary>Output files</summary>

- `assembly/unicycler/`
  - `*.scaffolds.fa.gz`: Unicycler scaffold assembly.
  - `*.assembly.gfa.gz`: Unicycler assembly graph in GFA format.
- `assembly/unicycler/bandage/`
  - `*.png`: Bandage visualisation for Unicycler assembly graph in PNG format.
  - `*.svg`: Bandage visualisation for Unicycler assembly graph in SVG format.

</details>

[Unicycler](https://github.com/rrwick/Unicycler) is an assembly pipeline for bacterial genomes. It can assemble Illumina-only read sets where it functions as a SPAdes-optimiser.

### minia

<details markdown="1">
<summary>Output files</summary>

- `assembly/minia/`
  - `*.contigs.fa`: Minia scaffold assembly.
  - `*.contigs.fa.gz`: Compressed Minia scaffold assembly.
  - `*.unitigs.fa.gz`: Minia unitigs fasta file.
  - `*.h5`: Minia h5 output file.

</details>

[Minia](https://github.com/GATB/minia) is a short-read assembler based on a de Bruijn graph, capable of assembling a human genome on a desktop computer in a day. The output of Minia is a set of contigs. Minia produces results of similar contiguity and accuracy to other de Bruijn assemblers.

### BLAST

<details markdown="1">
<summary>Output files</summary>

- `assembly/<ASSEMBLER>/blastn/`
  - `*results.blastn.txt`: BLAST results against the target virus.
  - `*.filter.blastn.txt`: Filtered BLAST results.
    - Applied filters by default are:
      - `qlen` (contig length) > 200 nt
      - `%cgAligned` (percentage of contig aligned) > 0.7 (70%)
    - Columns description (for more information see: https://www.metagenomics.wiki/tools/blast/blastn-output-format-6):
      - stitle: Subject Title. Name of the reference genome.
      - staxids: Subject Taxonomy ID(s), separated by a ';'. When blast database is not annotated with taxids, 0 will appear.
      - sscinames: Subject Scientific Name(s), separated by a ';'. Without taxid mapped blast database, N/A will appear.
      - qaccver: Query accesion version. Contig name.
      - saccver: Subject accession version. Reference genome accession version.
      - pident: Percentage of identical matches.
      - length: Alignment length.
      - mismatch: Number of mismatches.
      - gapopen: Number of gap openings.
      - qstart: Start of alignment in query (sample's contig).
      - qend: End of alignment in query (sample's contig).
      - sstart: Start of alignment in subject (reference genome).
      - send: Start of alignment in subject (reference genome).
      - evalue: Expect value.
      - bitscore: Bit score. The bit-score is the requires size of a sequence database in which the current match could be found just by chance. The bit-score is a log2 scaled and normalized raw-score. Each increase by one doubles the required database size (2bit-score).
      - slen: Subject (reference genome) sequence length.
      - qlen: Query (contig) sequence length.
      - qcovs: Query Coverage Per Subject.
      - %cgAligned: Percentage of contig covered in the alignment. It is calculated dividing `length/qlen`.
      - %refCovered: Percentage of reference genome covered in the alignment. It is calculated dividing `length/slen`.

**NB:** The value of `<ASSEMBLER>` in the output directory name above is determined by the `--assemblers` parameter (Default: 'spades').

</details>

[blastn](https://blast.ncbi.nlm.nih.gov/Blast.cgi?PAGE_TYPE=BlastSearch) is used to align the assembled contigs against the virus reference genome, alternatively a custom blast database can be supplied to align assembled contigs against.

### ABACAS

<details markdown="1">
<summary>Output files</summary>

- `assembly/<ASSEMBLER>/abacas/`
  - `*.abacas.bin`: Bin file that contains contigs that are not used in ordering.
  - `*.abacas.crunch`: Comparison file.
  - `*.abacas.fasta`: Ordered and orientated sequence file.
  - `*.abacas.gaps`: Gap information.
  - `*.abacas.gaps.tab`: Gap information in tab-delimited format.
  - `*.abacas.MULTIFASTA.fa`: A list of ordered and orientated contigs in a multi-fasta format.
  - `*.abacas.tab`: Feature file
  - `*.abacas.unused.contigs.out`: Information on contigs that have mapping information but could not be used in the ordering.
- `assembly/<ASSEMBLER>/abacas/nucmer/`: Folder containing the files generated by the NUCmer algorithm used by ABACAS.

**NB:** The value of `<ASSEMBLER>` in the output directory name above is determined by the `--assemblers` parameter (Default: 'spades').

</details>

[ABACAS](https://www.sanger.ac.uk/science/tools/pagit) was developed to rapidly contiguate (align, order, orientate), visualize and design primers to close gaps on shotgun assembled contigs based on a reference sequence.

### PlasmidID

<details markdown="1">
<summary>Output files</summary>

- `assembly/<ASSEMBLER>/plasmidid/<SAMPLE>/`
  - `*_final_results.html`: Summary file with reference coverage stats and contigs for visualization.
  - `*_final_results.tab`: Summary file with reference coverage stats and contigs.
  - `images/<SAMPLE>_<REF_NAME>.png`: PNG file with the visualization of the alignment between the viral assembly and the reference viral genome.
  - `logs/`: Log files.

**NB:** The value of `<ASSEMBLER>` in the output directory name above is determined by the `--assemblers` parameter (Default: 'spades').

</details>

[PlasmidID](https://github.com/BU-ISCIII/plasmidID) was used to graphically represent the alignment of the reference genome relative to a given assembly. This helps to visualize the coverage of the reference genome in the assembly. To find more information about the output files refer to the [documentation](https://github.com/BU-ISCIII/plasmidID/wiki/Understanding-the-image:-track-by-track).

### Assembly QUAST

<details markdown="1">
<summary>Output files</summary>

- `assembly/<ASSEMBLER>/quast.<ASSEMBLER>/`
  - `report.html`: Results report in HTML format. Also available in various other file formats i.e. `report.pdf`, `report.tex`, `report.tsv` and `report.txt`.

**NB:** The value of `<ASSEMBLER>` in the output directory name above is determined by the `--assemblers` parameter (Default: 'spades').

</details>

[QUAST](http://bioinf.spbau.ru/quast) is used to generate a single report with which to evaluate the quality of the _de novo_ assemblies across all of the samples provided to the pipeline. The HTML results can be opened within any browser (we recommend using Google Chrome). Please see the [QUAST output docs](http://quast.sourceforge.net/docs/manual.html#sec3) for more detailed information regarding the output files.

![MultiQC - QUAST contig counts](images/mqc_quast_plot.png)

## Illumina: HIV resistance detection

This output is only generated if `--perform_hiv_resistance` param is activated.

### sierra-local

[**sierra-local**](https://github.com/PoonLab/sierra-local/) is a Python3 implementation of the [Stanford University HIV Drug Resistance Database](https://hivdb.stanford.edu/) (HIVdb) [Sierra web service](https://hivdb.stanford.edu/page/webservice/).

It allows to generate **HIV-1 drug resistance predictions locally**, without the need to transmit patient data over a network. This provides full control over data provenance, security and regulatory compliance.

> _Sierra-local computes drug resistance predictions directly from consensus HIV-1 sequences, producing JSON-formatted output that includes key resistance-associated mutations and drug susceptibility scores._
> Within the HIV module of `nf-core/viralrecon`, sierra-local is executed using the consensus FASTA file generated for each sample.

<details markdown="1">
<summary>Output files</summary>

- `variants/<CALLER>/consensus/<CONSENSUS_CALLER>/hiv_resistance/sierra-local`
  - `*_resistance.json`: sierra-local resistance output JSON file. This JSON file summarizes the HIV drug resistance interpretation from a consensus sequence of the PR, RT and IN genes of HIV. It includes sequence metadata (`inputSequence`) (FASTA header and SHA-512 checksum), quality control messages (`validationResults`), detected mutations (`alignedGeneSequences`), and inferred drug resistance levels (`drugResistance`). This output contains information similar to that provided by the HIVdb's HTML output, and a complete document of this HTML output can be found in HIVdb's website [here](https://hivdb.stanford.edu/page/xml-2009-spec/).

**NB:** The value of `<CALLER>` and `<CONSENSUS_CALLER>` in the output directory name above is determined by the `--variant_caller` and `--consensus_caller` parameters (Default: `ivar` for both params when `-profile test_hiv` / `-profile hiv`).

</details>

### Liftoff

Only performed when the `--genome` is not `codfreq`. **[Liftoff](https://github.com/agshumate/Liftoff)** is a tool that accurately maps annotations in GFF or GTF between assemblies of the same, or closely-related species. Unlike current coordinate lift-over tools which require a pre-generated “chain” file as input, Liftoff is a standalone tool that takes two genome assemblies and a reference annotation as input and outputs an annotation of the target genome. Using the provided reference genome and the `.fasta` and `.gff`, annotation files are processed with to transfer the HIV gene annotations to the user’s specific reference genome.

Once the new `.gff` file is produced by Liftoff, an additional annotation step is performed. The variant caller outputs (based on **nucleotide-level variants**) are re-annotated using this updated `.gff`, generating a **secondary annotation layer**.

<details markdown="1">
<summary>Output files</summary>

- `variants/<CALLER>/consensus/<CONSENSUS_CALLER>/hiv_resistance/`
  - `liftoff/`
    - `<reference_basename>.gff`: Annotation GFF with the HIV genes specific annotations needed for the analysis.
    - `<reference_basename>.unmapped.txt`: Liftoff file containing unmapped features.
  - `liftoff_variants_long_table.csv`: Long format table similar to `variants_long_table.csv` for the `<reference_basename>.gff` annotation file needed for HIV resistance detection analysis.

**NB:** The value of `<CALLER>` and `<CONSENSUS_CALLER>` in the output directory name above is determined by the `--variant_caller` and `--consensus_caller` parameters (Default: `ivar` for both params when `--profile test_hiv` / `-profile hiv`).

</details>

### CodFreq

To obtain codon frequency information, `nf-core/viralrecon` integrates a modified version of [**codfreq**](https://github.com/hivdb/codfreq/) tool that can be found within [nf-core/viralrecon scripts](../bin/bam2codfreq.py).

- `variants/<CALLER>/consensus/<CONSENSUS_CALLER>/hiv_resistance/codfreq`
  - `*.codfreq`: CSV codfreq table with codon frequencies stimations. Contains seven columns:
  - `<reference_basename>.json`: Profile JSON file generated after the `<reference_basename>.gff` file by a [custom script](../bin/gff2json.py). Needed by codfreq to run.

| Column                | Description                                                         |
| :-------------------- | :------------------------------------------------------------------ |
| `gene`                | HIV gene (PR, RT, or IN)                                            |
| `position`            | Codon position at protein level                                     |
| `total`               | Total reads covering that position (triplet)                        |
| `codon`               | Nucleotide triplet or INDELS                                        |
| `count`               | Total reads supporting that codon                                   |
| `total_quality_score` | Quality score of that codon assigned by codfreq                     |
| `aa_codon`            | If the codon is multiple of 3, the corresponding aminoacid sequence |

### Custom HIV Resistance Reports

Using both **sierra-local**'s `*_resistance.json` and **custom codfreq**'s `*.codfreq` files, an [in-house script](../bin/resistance_tables.py) is used to generate HIV resistance reports needed for clinical purposes.

When `--split_hiv_fragments` is enabled, the pipeline additionally extracts separate HIV pol consensus fragments and analyzes them with Nextclade:

- `variants/<VARIANT_CALLER>/consensus/ivar/`
  - `<SAMPLE>.PR_RT.fa`: Consensus sequence containing the PR and RT genes.
  - `<SAMPLE>.IN.fa`: Consensus sequence containing the IN gene.
  - `<SAMPLE>.fragments.fa`: Multi-FASTA containing the PR-RT and IN consensus fragments.
- `variants/<CALLER>/consensus/<CONSENSUS_CALLER>/nextclade/`
  - `<SAMPLE>.fragments.csv`: Nextclade result for the separate PR-RT and IN fragments.

The fragment subtype results are combined with the whole-genome subtype result in the HIV resistance HTML report. If the PR-RT and IN subtypes differ, the report highlights this inconsistency.

- `variants/<CALLER>/consensus/<CONSENSUS_CALLER>/hiv_resistance/resistance_reports`
  - `*_mutation_table.csv`: CSV table with the mutations found by sierra-local with codon coverage and mutation frequencies integrated. It contains the following sixteen columns:
    - `Sample_name`: Name of the sample given by the samplesheet file.
    - `Gene_name`: Name of the gene containing the mutation. Only detects PR, RT and IN.
    - `Mutations`: Detected aminoacid mutation in this format `I72V` as `<reference_aminoacid><codon_position><alternative_aminoacid>`.
    - `Mutations_type`: Mutation's primary type. Can be `Major Mutation`, `Accessory Mutation` or `Other`.
    - `Mutations_comments`: Resistance comments from sierra-local software for that mutation. Can be empty if no comments where detected. Only major mutations contain comments.
    - `isInsertion`: If the mutation is an insertion `True`. Else `False`.
    - `isDeletion`: If the mutation is a deletion `True`. Else `False`.
    - `isApobecMutation`: If the mutation is an Apobec mutation found in `apobecs.csv` file `True`. Else `False`.
    - `isApobecDRM`: If the mutation is an Apobec DRM mutation found in `apobec_drms.json` file `True`. Else `False`.
    - `isUnusual`: If the mutation is an unusual mutation found in `rx-all_subtype-all.csv` file `True`. Else `False`.
    - `isSDRM`:If the mutation is a SDRM mutation found in `sdrms_hiv1.csv` file `True`. Else `False`.
    - `hasStop`: If the mutation has a Stop codon `True`. Else `False`.
    - `Mutation_AF`: Aminoacid mutation allele frequency. Calculated: (alternative_aminoacid total coverage) / (codon total coverage)
    - `Coverage`: Codon total coverage. Used to calculate `Mutation_AF`.
    - `INDEL>5%`: If INDELs represent >=5% of the codon reads/coverage `True`. Else `False`. Can be used to detect posible artifacts in a position if `isInsertion` and `isDeletion` are `False`.
    - `Notes`: Quality control messages from `validationResults` in sierra-local report.
  - `*_mutation_table_short.csv`: Subset of the `*_mutation_table.csv` table with only `Sample_name`, `Gene_name`, `Mutations`, `Mutations_type`, `Mutations_comments` columns, needed for wetlab puprposes.
  - `*_resistance_table.csv`: CSV table with the drug resistance found by sierra-local. It contains the following five columns:
    - `Sample_name`: Name of the sample given by the samplesheet file.
    - `Drug_class`: Call of the drug. It can be:
      - `PI`: Protease Inhibitors (PR gene associated)
      - `NRTI`: Nucleoside Reverse Transcriptase Inhibitors (RT gene associated)
      - `NNRTI`: Non-nucleoside Reverse Transcriptase Inhibitors (RT gene associated)
      - `INSTI`: Integrase Strand Transfer Inhibitors (IN gene associated)
    - `Drugs`: Name of the drug for which the susceptibility is being evaluated. Can be:
      - PR gene related (Protease Inhibitors):
        - `ATV/r`: atazanavir/r
        - `DRV/r`: darunavir/r
        - `LPV/r`: lopinavir/r
        - `FPV/r`: fosamprenavir/r
        - `IDV/r`: indinavir/r
        - `NFV`: nelfinavir
        - `SQV/r`: saquinavir/r
        - `TPV/r`: tipranavir/r
      - RT gene related:
        - Nucleoside Reverse Transcriptase Inhibitors (NRTI)
          - `ABC`: abacavir
          - `AZT`: zidovudine
          - `FTC`: emtricitabine
          - `3TC`: lamivudine
          - `TDF`: tenofovir
          - `D4T`: stavudine
          - `DDI`: didanosine
        - Non-nucleoside Reverse Transcriptase Inhibitors (NNRTI)
          - `DOR`: doravirine
          - `EFV`: efavirenz
          - `ETR`: etravirine
          - `NVP`: nevirapine
          - `RPV`: rilpivirine
          - `DPV`: dapivirine
      - IN gene related (Integrase Strand Transfer Inhibitors):
        - `BIC`: bictegravir
        - `CAB`: cabotegravir
        - `DTG`: dolutegravir
        - `EVG`: elvitegravir
        - `RAL`: raltegravir
    - `Total_score`: Drug-resistance score reported by `sierra-local`.
    - `Res_status`: Resistance status. Can be: `High-Level Resistance`, `Intermediate`, `Low-level resistance`, `Susceptible`, `Potential Low-Level Resistance`.
  - `<SAMPLE>_resistance_report.html`: HTML report with resistance and mutation results, designed to be as similar as possible to reports generated by [HIVdb](https://hivdb.stanford.edu/hivdb/by-reads). The report includes:
    - Sequence coverage summaries and missing codon ranges.
    - Whole-genome and, when enabled, PR-RT and IN Nextclade subtype information.
    - iVar variant and consensus parameter settings and the minimum allele frequency used for mutation filtering.
    - SDRM, unusual, APOBEC, stop-codon, missing-mutation, and partial-codon warnings.
    - Mutation coverage and allele frequencies.
    - Mutation rows with unchanged amino acids shown only with allele-frequency and coverage values.
    - Drug-resistance interpretations and comments.

Parameters used by `ivar variants` and `ivar consensus` are reported in the sequence summary box.

If you override these settings, please keep them synchronized with the corresponding `iVar` process parameters.

## Illumina: Workflow reporting and genomes

### MultiQC

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: a standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: directory containing parsed statistics from the different tools used in the pipeline.
  - `summary_variants_metrics_mqc.csv`: file containing a selection of read alignment and variant calling metrics. The same metrics will also be added to the top of the MultiQC report.
  - `summary_assembly_metrics_mqc.csv`: file containing a selection of read alignment and _de novo_ assembly related metrics. The same metrics will also be added to the top of the MultiQC report.

</details>

[MultiQC](http://multiqc.info) is a visualization tool that generates a single HTML report summarising all samples in your project. Most of the pipeline QC results are visualised in the report and further statistics are available in the report data directory.

Results generated by MultiQC collate pipeline QC from supported tools e.g. FastQC. The pipeline has special steps which also allow the software versions to be reported in the MultiQC output for future traceability. For more information about how to use MultiQC reports, see <http://multiqc.info>.

The default [`multiqc config file`](https://github.com/nf-core/viralrecon/blob/master/assets/multiqc_config_illumina.yaml) has been written in a way in which to structure these QC metrics to make them more interpretable in the final report.

The pipeline has special steps which also allow the software versions to be reported in the MultiQC output for future traceability. For more information about how to use MultiQC reports, see <http://multiqc.info>.

An example MultiQC report generated from a full-sized dataset can be viewed on the [nf-core website](https://nf-co.re/viralrecon/results).

### Reference genome files

<details markdown="1">
<summary>Output files</summary>

- `genome/`
  - `bowtie2/`: Bowtie 2 index for viral genome.
  - `blast_db/`: BLAST database for viral genome.
  - `kraken2_db/`: Kraken 2 database for host genome.
  - `snpeff_db/`: SnpEff database for viral genome.
  - `snpeff.config`: SnpEff config file for viral genome.
  - Unzipped genome fasta file for viral genome
  - Unzipped genome annotation GFF file for viral genome

</details>

A number of genome-specific files are generated by the pipeline because they are required for the downstream processing of the results. If the `--save_reference` parameter is provided then the Bowtie 2 alignment indices, BLAST and Kraken 2 databases downloaded/generated by the pipeline will be saved in the `genome/` directory. It is recommended to use the `--save_reference` parameter if you are using the pipeline to build a Kraken 2 database for the host genome. This can be quite a time-consuming process and it permits their reuse for future runs of the pipeline or for other purposes.

# Nanopore: Pipeline overview

- [Nanopore: Pipeline overview](#nanopore-pipeline-overview)
  - [Nanopore: Preprocessing](#nanopore-preprocessing)
    - [Nanopore: pycoQC](#nanopore-pycoqc)
    - [Nanopore: artic guppyplex](#nanopore-artic-guppyplex)
    - [Nanopore: NanoPlot](#nanopore-nanoplot)
    - [Nanopore: Kraken2](#nanopore-kraken2)
  - [Nanopore: Mapping, Variant calling and consensus](#nanopore-mapping-variant-calling-and-consensus)
    - [Nanopore: ARTIC](#nanopore-artic)
    - [Nanopore: minimap2, Clair3 and bcftools](#nanopore-minimap2-clair3-and-bcftools)
  - [Nanopore: Downstream analysis](#nanopore-downstream-analysis)
    - [Nanopore: SAMtools](#nanopore-samtools)
    - [Nanopore: mosdepth](#nanopore-mosdepth)
    - [Nanopore: BCFTools](#nanopore-bcftools)
    - [Nanopore: SnpEff and SnpSift](#nanopore-snpeff-and-snpsift)
    - [Nanopore: QUAST](#nanopore-quast)
    - [Nanopore: Pangolin](#nanopore-pangolin)
    - [Nanopore: Nextclade](#nanopore-nextclade)
    - [Nanopore: Freyja](#nanopore-freyja)
    - [Nanopore: Variants long table](#nanopore-variants-long-table)
  - [Nanopore: Workflow reporting](#nanopore-workflow-reporting)
    - [Nanopore: MultiQC](#nanopore-multiqc)
- [Pipeline information](#pipeline-information)

## Nanopore: Preprocessing

A file called `summary_variants_metrics_mqc.csv` containing a selection of read alignment and variant calling metrics will be saved in the `multiqc/` output directory. The same metrics will also be added to the top of the MultiQC report.

### Nanopore: pycoQC

<details markdown="1">
<summary>Output files</summary>

- `pycoqc/`
  - `*.html` and `.json` file that includes a run summary and graphical representation of various QC metrics including distribution of read length, distribution of read quality scores, mean read quality per sequence length, output per channel over experiment time and percentage of reads per barcode.

</details>

[PycoQC](https://github.com/a-slide/pycoQC) compute metrics and generate QC plots using the sequencing summary information generated by basecalling/demultiplexing tools such as Guppy e.g. distribution of read length, read length over time, number of reads per barcode and other general stats.

<p align="center"><img src="images/pycoqc_readsperbarcode.png" alt="PycoQC - Number of reads per barcode" width="500"></p>

### Nanopore: artic guppyplex

<details markdown="1">
<summary>Output files</summary>

- `guppyplex/`
  - `*.fastq.gz` files generated by aggregate pre-demultiplexed reads from MinKNOW/Guppy. These files are not saved by default but can be via a custom config file such as the one below.

```nextflow
process {
    withName: 'ARTIC_GUPPYPLEX' {
        publishDir = [
            path: { "${params.outdir}/guppyplex" },
            mode: params.publish_dir_mode,
            pattern: "*.fastq.gz",
            enabled: true
        ]
    }
}
```

</details>

The [artic guppyplex](https://artic.readthedocs.io/en/latest/commands/) tool from the [ARTIC field bioinformatics pipeline](https://github.com/artic-network/fieldbioinformatics) is used to perform length filtering of the demultiplexed Nanopore reads obtained per barcode. This essentially filters out chimeric reads that may be generated by the ARTIC protocol. The pipeline uses a default minimum and maximum read length of 400 and 700, respectively as tailored for the [nCoV-2019 primer set](https://artic.network/ncov-2019/ncov2019-bioinformatics-sop.html). However, you may need to adjust these for different primer schemes e.g. by using the minimum length of the amplicons (`--min-length`) as well as the maximum length plus 200 (`--max-length`).

### Nanopore: NanoPlot

<details markdown="1">
<summary>Output files</summary>

- `nanoplot/<SAMPLE>/`
  - Per-sample `*.html` files for QC metrics and individual `*.png` image files for plots.

</details>

[NanoPlot](https://github.com/wdecoster/NanoPlot) it a tool that can be used to produce general quality metrics from various Nanopore-based input files including fastq files e.g. quality score distribution, read lengths and other general stats.

<p align="center"><img src="images/nanoplot_readlengthquality.png" alt="Nanoplot - Read quality vs read length" width="600"></p>

### Nanopore: Kraken2

<details markdown="1">
<summary>Output files</summary>

- `kraken2/`
  - `*.kraken2.report.txt`: Kraken 2 taxonomic report. See [here](https://ccb.jhu.edu/software/kraken2/index.shtml?t=manual#sample-report-output-format) for a detailed description of the format.
  - `*.classified.fastq.gz`: Fastq file with reads that classified with the database.
  - `*.unclassified.fastq.gz`: Fastq file with reads that were not classified with the database.

</details>

[Kraken 2](https://ccb.jhu.edu/software/kraken2/index.shtml?t=manual) is a sequence classifier that assigns taxonomic labels to DNA sequences. Kraken 2 examines the k-mers within a query sequence and uses the information within those k-mers to query a database. That database maps k-mers to the lowest common ancestor (LCA) of all genomes known to contain a given k-mer.

We use a Kraken 2 database in this workflow to filter out reads specific to the host genome before performing the _de novo_ assembly steps in the pipeline. This filtering is not performed in the variant calling arm of the pipeline by default but Kraken 2 is still run to obtain an estimate of host reads, however, the filtering can be amended via the `--kraken2_variants_host_filter` parameter.

![MultiQC - Kraken 2 classification plot](images/mqc_kraken2_plot.png)

## Nanopore: Mapping, Variant calling and consensus

The output directory depends on the value provided to `--mapper_nanopore`:

- `artic/`: generated when using `--mapper_nanopore artic`. ARTIC performs mapping, variant calling and consensus generation.
- `minimap2/`: generated when using `--mapper_nanopore minimap2`. Minimap2 performs mapping, Clair3 performs variant calling and BCFtools generates the consensus.

### Nanopore: ARTIC

When `--mapper_nanopore artic` is selected, the pipeline uses the [`artic minion`](https://artic.readthedocs.io/en/latest/commands/#minion) command from the [ARTIC field bioinformatics pipeline](https://github.com/artic-network/fieldbioinformatics). ARTIC performs the core Nanopore amplicon workflow: read alignment against the reference genome, primer-aware processing, variant calling and consensus generation. The resulting BAM, VCF and consensus FASTA files are written under the `artic/` output directory.

> [!WARNING]
> Please take into account that `artic minion` requires the primer BED file supplied via `--primer_bed` to be in **BED7** format — see [Usage - Primer BED file format](usage.md#primer-bed-file-format) for details.

<details markdown="1">
<summary>Output files</summary>

- For `--mapper_nanopore 'artic'`: `artic/`
  - `*.consensus.fasta`: Consensus fasta file generated by artic minion.
  - `*.pass.unique.vcf.gz`: VCF file containing unique variants passing quality filters.
  - `*.pass.unique.vcf.gz.tbi`: VCF index file containing unique variants passing quality filters.
  - `*.pass.vcf.gz`: VCF file containing variants passing quality filters.
  - `*.pass.vcf.gz.tbi`: VCF index file containing variants passing quality filters.
  - `*.primers.vcf`: VCF file containing variants found in primer-binding regions.
  - `*.merged.vcf`: VCF file containing all detected variants.
  - `*.merged.vcf.gz`: Compressed VCF file containing all detected variants.
  - `*.merged.vcf.gz.tbi`: Index file for compressed merged VCF.
  - `*.normalised.vcf.gz`: Normalised VCF file.
  - `*.normalised.vcf.gz.tbi`: Index file for normalised VCF.
  - `*.fail.vcf`: VCF file containing variants failing quality filters.
  - `*.sorted.bam`: BAM file generated by initial alignment.
  - `*.sorted.bam.bai`: BAM index file generated by initial alignment.
  - `*.trimmed.rg.sorted.bam`: BAM file without primer-binding site trimming.
  - `*.trimmed.rg.sorted.bam.bai`: BAM index file without primer-binding site trimming.
  - `*.1.trimmed.rg.sorted.bam` and `*.2.trimmed.rg.sorted.bam`: Per-read-group trimmed BAM files.
  - `*.1.trimmed.rg.sorted.bam.bai` and `*.2.trimmed.rg.sorted.bam.bai`: Per-read-group trimmed BAM index files.
  - `*.primertrimmed.rg.sorted.bam`: BAM file generated after primer-binding site trimming.
  - `*.primertrimmed.rg.sorted.bam.bai`: BAM index file generated after primer-binding site trimming.

</details>

### Nanopore: minimap2, Clair3 and bcftools

When `--mapper_nanopore minimap2` is selected, the pipeline uses [minimap2](https://github.com/lh3/minimap2) to align Nanopore reads to the reference genome. Minimap2 is a fast sequence aligner designed for long-read data and is widely used for Oxford Nanopore and PacBio mapping.

Variants are then called with [Clair3](https://github.com/HKU-BAL/Clair3), a deep-learning-based small variant caller for long-read sequencing data. Clair3 requires an appropriate model for the sequencing chemistry and basecaller used; these can be provided with the `--clair3_model_dir` and `--clair3_model` parameters.

The final consensus sequence is generated with [BCFtools](https://github.com/samtools/bcftools), using the filtered and normalised Clair3 variant calls. BCFtools provides utilities for manipulating VCF/BCF files and generating consensus FASTA sequences from a reference genome and a set of variants.

<details markdown="1">
<summary>Output files</summary>

- `minimap2/`
  - `minimap2/index/`
    - `*.mmi`: Minimap2 index fo the reference genome.
  - `minimap2/align/`
    - `*.sort.bam`: Coordinate sorted BAM file generated after minimap2 alignment. This is the primary alignment BAM used by the minimap2/Clair3 variant calling workflow.
    - `*.sort.bam.bai`: Index file for the coordinate sorted minimap2 BAM file.
  - `minimap2/clair3/`
    - `*merge_output.vcf.gz`: Raw Clair3 variant calls.
    - `*.filtered.vcf.gz`: Clair3 variants after filtering (`FORMAT/DP >= 20`).
    - `*.filtered.vcf.gz.tbi`: Index file for filtered Clair3 variants.
    - `*.normalised.vcf.gz`: Normalised Clair3 variants.
    - `*.normalised.vcf.gz.tbi`: Index file for normalised Clair3 variants.
  - `minimap2/bcftools/`
    - `*.consensus.fa`: Consensus fasta file generated with BCFtools.
    - `*.consensus.vcf.gz`: VCF file used for consensus generation (variants with `FORMAT/AF >= 0.75`).
    - `*.consensus.vcf.gz.tbi`: Index file for consensus VCF.

</details>

## Nanopore: Downstream analysis

### Nanopore: SAMtools

<details markdown="1">
<summary>Output files</summary>

- `<MAPPER>/align/`
  - `*.mapped.sorted.bam`: Coordinate sorted BAM file after removing unmapped reads from the primary alignment BAM generated either with artic or minimap2.
  - `*.mapped.sorted.bam.bai`: Index file for the mapped-read-only BAM file.
- `<MAPPER>/samtools_stats/`
  - SAMtools `*.mapped.sorted.bam.flagstat`, `*.mapped.sorted.bam.idxstats` and `*.mapped.sorted.bam.stats` files generated from the alignment files.

**NB:** The value of `<MAPPER>` in the output directory name above is determined by `--mapper_nanopore` (`artic` or `minimap2`).

</details>

BAM files containing the original alignments from either ARTIC or Minimap2 are further processed with [SAMtools](http://samtools.sourceforge.net/) to remove unmapped reads as well as to generate read mapping statistics.

![MultiQC - SAMtools alignment scores plot](images/mqc_samtools_stats_plot.png)

### Nanopore: mosdepth

<details markdown="1">
<summary>Output files</summary>

- `<MAPPER>/mosdepth/genome/`
  - `all_samples.mosdepth.coverage.tsv`: File aggregating genome-wide coverage values across all samples used for plotting.
  - `*.mosdepth.coverage.pdf`: Whole-genome coverage plot.
  - `*.mosdepth.coverage.tsv`: File containing coverage values for the above plot.
  - `*.mosdepth.summary.txt`: Summary metrics including mean, min and max coverage values.
- `<MAPPER>/mosdepth/amplicon/`
  - `all_samples.mosdepth.coverage.tsv`: File aggregating per-amplicon coverage values across all samples used for plotting.
  - `all_samples.mosdepth.heatmap.pdf`: Heatmap showing per-amplicon coverage across all samples.
  - `*.mosdepth.coverage.pdf`: Bar plot showing per-amplicon coverage for an individual sample.
  - `*.mosdepth.coverage.tsv`: File containing per-amplicon coverage values for the above plot.
  - `*.mosdepth.summary.txt`: Summary metrics including mean, min and max coverage values.

</details>

[mosdepth](mosdepth) is a fast BAM/CRAM depth calculation for WGS, exome, or targeted sequencing. mosdepth is used in this pipeline to obtain genome-wide coverage values in 200bp windows and to obtain amplicon/region-specific coverage metrics. The results are then either rendered in MultiQC (genome-wide coverage) or are plotted using custom `R` scripts.

![R - Samples amplicon coverage heatmap ](images/r_amplicon_heatmap.png)

![R - Sample genome-wide coverage plot](images/r_genome_coverage.png)

<p align="center"><img src="images/r_amplicon_barplot.png" alt="R - Sample per-amplicon coverage plot"></p>

### Nanopore: BCFTools

<details markdown="1">
<summary>Output files</summary>

- `<MAPPER>/bcftools_stats/`
  - `*.bcftools_stats.txt`: Statistics and counts obtained from VCF file.

</details>

[BCFtools](http://samtools.github.io/bcftools/bcftools.html) is a set of utilities that manipulate variant calls in [VCF](https://vcftools.github.io/specs.html) and its binary counterpart BCF format. It can also be used to generate statistics and counts obtained from VCF files as used here.

![MultiQC - BCFTools variant counts](images/mqc_bcftools_stats_plot.png)

### Nanopore: SnpEff and SnpSift

<details markdown="1">
<summary>Output files</summary>

- `<MAPPER>/snpeff/`
  - `*.snpeff.csv`: Variant annotation csv file.
  - `*.snpeff.genes.txt`: Gene table for annotated variants.
  - `*.snpeff.summary.html`: Summary html file for variants.
  - `*.snpeff.vcf.gz`: VCF file with variant annotations.
  - `*.snpeff.vcf.gz.tbi`: Index for VCF file with variant annotations.
  - `*.snpsift.txt`: SnpSift summary table.
- `<MAPPER>/snpeff/bcftools_stats/`
  - `*.snpeff.bcftools_stats.txt`: Statistics and counts obtained from SnpEff VCF file.

</details>

[SnpEff](http://snpeff.sourceforge.net/SnpEff.html) is a genetic variant annotation and functional effect prediction toolbox. It annotates and predicts the effects of genetic variants on genes and proteins (such as amino acid changes).

[SnpSift](http://snpeff.sourceforge.net/SnpSift.html) annotates genomic variants using databases, filters, and manipulates genomic annotated variants. After annotation with SnpEff, you can use SnpSift to help filter large genomic datasets in order to find the most significant variants.

![MultiQC - SnpEff annotation counts](images/mqc_snpeff_plot.png)

### Nanopore: QUAST

<details markdown="1">
<summary>Output files</summary>

- `<MAPPER>/quast/`
  - `report.html`: Results report in HTML format. Also available in various other file formats i.e. `report.pdf`, `report.tex`, `report.tsv` and `report.txt`.

</details>

[QUAST](http://bioinf.spbau.ru/quast) is used to generate a single report with which to evaluate the quality of the consensus sequence across all of the samples provided to the pipeline. The HTML results can be opened within any browser (we recommend using Google Chrome). Please see the [QUAST output docs](http://quast.sourceforge.net/docs/manual.html#sec3) for more detailed information regarding the output files.

### Nanopore: Pangolin

<details markdown="1">
<summary>Output files</summary>

- `<MAPPER>/pangolin/`
  - `*.pangolin.csv`: Lineage analysis results from Pangolin.
  - `pangolin_db`: When `pango_database` is not provided, pangolin will attempt to auto-update its database before running the pipeline. The used database is stored in this folder and may be useful for replication. Can be given as `pango_database` input directory.

</details>

Phylogenetic Assignment of Named Global Outbreak LINeages ([Pangolin](https://github.com/cov-lineages/pangolin)) has been used extensively during the COVID-19 pandemic to assign lineages to SARS-CoV-2 genome sequenced samples. A [web application](https://pangolin.cog-uk.io/) also exists that allows users to upload genome sequences via a web browser to assign lineages to genome sequences of SARS-CoV-2, view descriptive characteristics of the assigned lineage(s), view the placement of the lineage in a phylogeny of global samples, and view the temporal and geographic distribution of the assigned lineage(s).

### Nanopore: Nextclade

<details markdown="1">
<summary>Output files</summary>

- `<MAPPER>/nextclade/`
  - `*.csv`: Analysis results from Nextclade containing genome clade assignment, mutation calling and sequence quality checks.

</details>

[Nextclade](https://github.com/nextstrain/nextclade) performs viral genome clade assignment, mutation calling and sequence quality checks for the consensus sequences generated in this pipeline. Similar to Pangolin, it has been used extensively during the COVID-19 pandemic. A [web application](https://clades.nextstrain.org/) also exists that allows users to upload genome sequences via a web browser.

### Nanopore: Freyja

<details markdown="1">
<summary>Output files</summary>

- `<MAPPER>/freyja/demix`
  - `*.tsv`: Analysis results including the lineages present, their corresponding abundances, and summarization by constellation
- `<MAPPER>/freyja/SARS-CoV-2`
  - `curated_lineages.json`: Dataset containing lineage metadata that correspond to barcodes.
  - `lineages.yml`: Dataset containing the lineage topology.
  - `pathogen_config.yml`: Dataset configuration file.
  - `usher_barcodes.feather`: Dataset containing lineage defining barcodes.
- `<MAPPER>/freyja/variants`
  - `*.variants.tsv`: Analysis results including identified variants in a gff-like format
  - `*.depth.tsv`: Analysis results including the depth of the identified variants
- `<MAPPER>/freyja/bootstrap`
  - `*lineages.csv` Analysis results inculding lineages present and their corresponding abundances with variation identified through bootstrapping
  - `*summarized.csv`Analysis results inculding lineages present but summarized by constellation and their corresponding abundances with variation identified through bootstrapping

</details>

[Freyja](https://github.com/andersen-lab/Freyja) is a tool to recover relative lineage abundances from mixed SARS-CoV-2 samples from a sequencing dataset (BAM aligned to the Hu-1 reference). The method uses lineage-determining mutational "barcodes" derived from the [UShER](https://usher-wiki.readthedocs.io/en/latest/#) global phylogenetic tree as a basis set to solve the constrained (unit sum, non-negative) de-mixing problem.

<p align="center"><img src="images/freyja_screenshot.png" alt="Freyja screenshot"></p>

### Nanopore: Variants long table

<details markdown="1">
<summary>Output files</summary>

- `<MAPPER>/`
  - `variants_long_table.csv`: Long format table collating per-sample information for individual variants, functional effect prediction and lineage analysis.
  - `additional_variants_long_table.csv`: Long format table similar to `variants_long_table.csv` for additional annotation file with overlapping annotation features.

</details>

Create variants long format table collating per-sample information for individual variants ([`BCFTools`](http://samtools.github.io/bcftools/bcftools.html)), functional effect prediction ([`SnpSift`](http://snpeff.sourceforge.net/SnpSift.html)) and lineage analysis ([`Pangolin`](https://github.com/cov-lineages/pangolin)). The value of `<MAPPER>` is determined by `--mapper_nanopore` (`artic` or `minimap2`).

The more pertinent variant information is summarised in this table to make it easier for researchers to assess the impact of variants found amongst the sequenced sample(s). An example of the fields included in the table are shown below:

```bash
SAMPLE,CHROM,POS,REF,ALT,FILTER,DP,REF_DP,ALT_DP,AF,GENE,EFFECT,HGVS_C,HGVS_P,HGVS_P_1LETTER,CALLER,LINEAGE
SAMPLE1_PE,MN908947.3,241,C,T,PASS,489,4,483,0.99,orf1ab,upstream_gene_variant,c.-25C>T,.,.,ivar,B.1
SAMPLE1_PE,MN908947.3,1875,C,T,PASS,92,62,29,0.32,orf1ab,missense_variant,c.1610C>T,p.Ala537Val,p.A537V,ivar,B.1
SAMPLE1_PE,MN908947.3,3037,C,T,PASS,213,0,213,1.0,orf1ab,synonymous_variant,c.2772C>T,p.Phe924Phe,p.F924F,ivar,B.1
SAMPLE1_PE,MN908947.3,11719,G,A,PASS,195,9,186,0.95,orf1ab,synonymous_variant,c.11454G>A,p.Gln3818Gln,p.Q3818Q,ivar,B.1
```

Table columns:

- SAMPLE: sample name
- CHROM: Reference/fragment ID
- POS: Position of the variant respect to the reference genome
- REF: Reference allele
- ALT: Alternative allele
- FILTER: Column indicating if the variant passed the filters. If PASS the variant passed all the filters. If not, the name of the filter that wasn't passed will appear.
- DP: Position read depth
- REF_DP: Reference allele depth
- ALT_DP: Alternative allele depth
- AF: Alternative allele frequency
- GENE: Gene name in annotation file​
- EFFECT: Effect of the variant
- HGVS_C: Position annotation at CDS level
- HGVS_P: Position annotation at protein level
- HGVS_P_1LETTER: Position annotation at protein level with the aminoacid annotation in 1 letter format
- Caller: Variant caller used​​

## Nanopore: Workflow reporting

### Nanopore: MultiQC

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: a standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: directory containing parsed statistics from the different tools used in the pipeline.
  - `summary_variants_metrics_mqc.csv`: file containing a selection of read alignmnet and variant calling metrics. The same metrics will also be added to the top of the MultiQC report.

</details>

![MultiQC - FastQC adapter content plot](images/mqc_fastqc_adapter.png)

Results generated by MultiQC collate pipeline QC from pycoQC, samtools, mosdepth, BCFTools, SnpEff and QUAST.

The default [`multiqc config file`](https://github.com/nf-core/viralrecon/blob/master/assets/multiqc_config_nanopore.yaml) has been written in a way in which to structure these QC metrics to make them more interpretable in the final report.

The pipeline has special steps which also allow the software versions to be reported in the MultiQC output for future traceability. For more information about how to use MultiQC reports, see <http://multiqc.info>.

An example MultiQC report generated from a full-sized dataset can be viewed on the [nf-core website](https://nf-co.re/viralrecon/results).

# Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report.html`, `execution_timeline.html`, `execution_trace.txt` and `pipeline_dag.dot`/`pipeline_dag.svg`.
  - Reports generated by the pipeline: `pipeline_report.html`, `pipeline_report.txt` and `software_versions.yml`. The `pipeline_report*` files will only be present if the `--email` / `--email_on_fail` parameter's are used when running the pipeline.
  - Reformatted samplesheet files used as input to the pipeline: `samplesheet.valid.csv`.
  - Parameters used by the pipeline run: `params.json`.

</details>

[Nextflow](https://docs.seqera.io/platform-cloud/reports/overview) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.
