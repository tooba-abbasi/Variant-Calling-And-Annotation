# Methodology and scope

## Example design

The original fourteen-stage workflow is retained, including its chromosome-17 demonstration, GATK hard-filter criteria and ANNOVAR database versions. Paths and sample parameters are now configurable, and all stages share the same filenames. The repository is a single-sample germline SNP/indel example, not a family-based variant-discovery, segregation, CNV, transcriptomic or pathway-analysis pipeline.

The example aligns against the full GRCh38 reference and restricts the marked BAM to the configured contig before recalibration and calling. This matches the region of the known-sites subsets; it is not a claim that chromosome-only BQSR is the best strategy for exome-wide analysis. For a real cohort, use a validated, consistent full analysis design and capture intervals as appropriate.

## Resources and quality checks

- Reference: Broad GRCh38 `Homo_sapiens_assembly38.fasta` (the original resource URL).
- Known sites: `dbsnp_146.hg38`, `Mills_and_1000G_gold_standard.indels.hg38`, and `1000G_phase1.snps.high_confidence.hg38`. The original BQSR inputs are Mills and 1000 Genomes high-confidence SNPs; dbSNP is retrieved and subset for reference but not used in that step.
- Before running, check FASTQ pairing, read quality, reference identity, contig names, index compatibility and resource checksums. FASTQC is a diagnostic report, not an automated pass/fail decision.
- The single read group is for a single library/run example. Multiple libraries or lanes require correct separate read-group metadata; do not collapse them indiscriminately.
- Inspect mapping/coverage metrics, duplicate metrics and BQSR tables before variant interpretation.
- `GenotypeGVCFs` processes the example single gVCF. Cohort analysis requires an appropriate multi-sample import/combination and genotyping design.
- Record the exact software versions, reference identity, input provenance, parameters and database versions for scientific reproducibility.

## Hard filters

The script retains the original example cutoffs and marks records whose annotations trigger the filter. These are not universal quality standards.

| Variant type | Filter expression |
| --- | --- |
| SNP | QD < 2.0 |
| SNP | FS > 60.0 |
| SNP | SOR > 3.0 |
| SNP | MQ < 40.0 |
| SNP | MQRankSum < -12.5 |
| SNP | ReadPosRankSum < -8.0 |
| Indel | QD < 2.0 |
| Indel | FS > 200.0 |
| Indel | ReadPosRankSum < -20.0 |

Review missing annotations and mixed/complex variants: the SNP/indel split does not necessarily retain every raw record type. Filter-tagged and PASS records are merged, not filtered down to PASS-only. Validate thresholds against the assay and dataset.

## Annotation

Configure `ANNOVAR_HOME` and `ANNOVAR_DB` in `config.env`. Install ANNOVAR under its applicable terms and obtain the following compatible hg38 database versions according to their distribution terms:

| Protocol | Purpose |
| --- | --- |
| refGene | Gene/transcript effects |
| avsnp150 | Known variant identifiers |
| gnomad211_genome | Population frequency |
| clinvar_20221231 | Archived clinical assertions |
| cosmic70 | Somatic cancer variant catalogue |
| dbnsfp42a | Functional prediction annotations |

The script checks for the primary `hg38_<protocol>.txt` files and refGene mRNA FASTA. Install any required accompanying indexes and resources according to ANNOVAR's documentation. These are historical versions from the original script, not necessarily current or available to every user. Verify access, compatibility and terms; intentionally changing versions requires updating the protocol list. Clinical assertions and functional predictions are annotations, not diagnostic conclusions.

The script converts the merged VCF to ANNOVAR input; it does not remove non-PASS calls. Keep the source VCF for provenance and review.

## References and further reading

- [GATK: Base Quality Score Recalibration](https://gatk.broadinstitute.org/hc/en-us/articles/360035890531-Base-Quality-Score-Recalibration-BQSR)
- [GATK documentation](https://gatk.broadinstitute.org/)
- [ANNOVAR input formats](https://annovar.openbioinformatics.org/en/latest/user-guide/input/)
- [ANNOVAR documentation](https://annovar.openbioinformatics.org/)
- [SAMtools and BCFtools](https://www.htslib.org/)
- McKenna et al., 2010. The Genome Analysis Toolkit: a MapReduce framework for analyzing next-generation DNA sequencing data. *Genome Research*.
- Wang et al., 2010. ANNOVAR: functional annotation of genetic variants from high-throughput sequencing data. *Nucleic Acids Research*.

## Data handling

No participant-level data, cohort manifests, individual variant results, private filesystem locations, or proprietary databases are needed to review the repository. Keep authorized input reads, references, and all generated results outside version control. The ignore rules are safeguards, not an access-control mechanism. The repository's smoke test creates temporary placeholders and uses no human data.
