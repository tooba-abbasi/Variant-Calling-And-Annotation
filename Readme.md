# Variant Calling and Annotation

A configurable Bash workflow for germline small-variant discovery and functional annotation from paired-end sequencing reads, using the GRCh38 human reference, GATK and ANNOVAR.

I originally developed this repository as part of my bioinformatics training and research. My MS research focused on family-based whole-exome sequencing and the genetics of autism spectrum disorder. This repository is a **single-sample, chromosome-17 example** of the underlying variant-processing methodology, not the complete family-based thesis analysis or its results.

## Workflow

```mermaid
flowchart LR
    A[Paired-end FASTQ] --> B[FastQC]
    A --> C[BWA-MEM and BAM sorting]
    R[GRCh38 reference and indexes] --> C
    C --> D[Mark duplicates]
    D --> E[Contig-specific BQSR]
    K[GRCh38 known sites] --> E
    E --> F[HaplotypeCaller gVCF]
    F --> G[GenotypeGVCFs]
    G --> H[SNP and indel hard filtering]
    H --> I[ANNOVAR annotation]
```

| Stages | Purpose | Tools |
| --- | --- | --- |
| 01–03, 05 | Prepare and index the GRCh38 reference | wget, samtools, GATK, BWA |
| 04 | Inspect read quality | FastQC |
| 06–07 | Align paired reads, add read groups, sort and mark duplicates | BWA-MEM, samtools, GATK |
| 08–10 | Prepare known sites and recalibrate base qualities for the example contig | bcftools, tabix, GATK |
| 11–12 | Generate a gVCF and genotype a single sample | GATK |
| 13 | Flag SNP and indel records with hard-filter criteria | GATK |
| 14 | Add gene, population and functional annotations | ANNOVAR |

## Repository structure

```text
scripts_/            Numbered Bash stages (01–14) and shared configuration
config.example.env   Example settings for local use
docs/workflow.md     Methodology, assumptions and limitations
tests/               Offline smoke test with simulated tool calls
work/                Generated locally; excluded from Git
```

## Getting started

### 1. Prepare software and inputs

Use Bash on Linux or WSL, and install:

- [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/)
- [BWA](https://github.com/lh3/bwa), [samtools](https://www.htslib.org/), [bcftools](https://samtools.github.io/bcftools/) and tabix
- [GATK 4](https://gatk.broadinstitute.org/) with its compatible Java runtime
- wget, gzip and Perl; R and required packages only if enabling BQSR plots
- [ANNOVAR](https://annovar.openbioinformatics.org/) and its locally installed hg38 databases (for stage 14)

Use paired-end germline sequencing reads you have permission to process. No human sequencing reads, individual genotypes, cohort files, reference files or ANNOVAR databases are distributed here.

### 2. Configure the example

From the repository root:

```bash
cp config.example.env config.env
mkdir -p work/samples
# Put authorized paired FASTQs at work/samples/Example_1.fastq
# and work/samples/Example_2.fastq, or set READ1 and READ2 in config.env.
```

Edit the local configuration for the sample, input paths, contig, platform, thread count and ANNOVAR installation. Custom paths should be absolute. The default example uses `chr17` and four threads. Keep the sample identifier, reference, known sites and indexes consistent; start with a clean work directory when changing references. The configuration is a trusted local Bash file; do not add secrets or untrusted commands.

### 3. Run the workflow in order

The download stages use the original public Broad GRCh38 resource URLs and can require substantial storage and network time. They skip existing nonempty files. Confirm resource availability, checksums and assembly compatibility independently. If you already have the matching reference and known sites, place them in the configured locations and skip the corresponding downloads.

```bash
for stage in scripts_/[0-9][0-9]_*.sh; do
    bash "$stage" || break
done
```

Alternatively, run each numbered script individually and inspect its output before proceeding. Review FastQC results before alignment. Stage 14 requires the original database protocols to be installed separately; see [workflow notes](docs/workflow.md#annotation).

### 4. Inspect the outputs

| Output | Location (default configuration) |
| --- | --- |
| Read-quality reports | `work/fastqc_reports/` |
| Coordinate-sorted, duplicate-marked BAMs | `work/alignments/` |
| Recalibrated BAM and quality tables | `work/bqsr/` |
| Single-sample gVCF | `work/variants/Example.chr17.g.vcf.gz` |
| Genotyped variants | `work/variants/Example.chr17.raw.vcf.gz` |
| Filter-flagged SNPs and indels | `work/variants/Example.chr17.filtered.vcf.gz` |
| Annotated variant table | `work/variants/Example.chr17.annotated.hg38_multianno.txt` |

The hard-filtering stage retains records flagged as failing the criteria. It does not create a PASS-only variant set. Review the VCF's FILTER field before downstream analysis.

## Validation and limitations

```bash
for script in scripts_/*.sh; do bash -n "$script" || exit 1; done
python3 tests/smoke_test.py
```

The smoke test uses simulated commands and synthetic placeholders, without downloading anything or analyzing genomic data. It checks configuration, stage ordering, read groups, file handoffs, preserved filter thresholds and annotation parameters. It does **not** certify tool compatibility, scientific correctness, clinical performance or reproduction of my thesis. Run and validate the real tools on appropriate authorized input before relying on results.

See [methodology and limitations](docs/workflow.md) for the original filtering choices, resource versions, annotation databases and references.

## Acknowledgements

The workflow builds on the tools and methods published by their respective authors, including McKenna et al. (2010), *The Genome Analysis Toolkit*, and Wang et al. (2010), *ANNOVAR: functional annotation of genetic variants*. The original research scripts are my own work; the portability, tests and documentation update was AI-assisted.

Shared for educational and research purposes. Respect the separate terms of software, databases and data sources. This is not a clinical diagnostic pipeline.
