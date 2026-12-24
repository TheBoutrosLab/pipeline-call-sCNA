# call-sCNA

[![GitHub release](https://img.shields.io/github/v/release/theboutroslab/pipeline-call-sCNA)](https://github.com/theboutroslab/pipeline-call-sCNA/actions/workflows/prepare-release.yaml)

- [Overview](#overview)
- [How to run](#how-to-run)
- [Flow diagram](#flow-diagram)
- [Pipeline steps](#pipeline-steps)
- [Inputs](#inputs)
- [Configuration](#configuration)
- [Outputs](#outputs)
- [Profiles](#profiles)
- [References](#references)
- [Discussions](#discussions)
- [Contributors](#contributors)
- [License](#license)

## Overview

call-sCNA is a Nextflow pipeline for calling somatic copy-number aberrations (sCNAs) from one tumour BAM and its matched normal BAM. It supports three callers:

- [CNV_FACETS](https://github.com/dariober/cnv_facets), a wrapper around [FACETS](https://github.com/mskcc/facets), for whole-genome, whole-exome, and targeted sequencing.
- [Battenberg](https://github.com/Wedge-lab/battenberg) for clonal and subclonal copy-number analysis of whole-genome sequencing data.
- [DELLY](https://github.com/dellytools/delly) for read-depth copy-number calling of whole-genome sequencing data, optionally informed by germline SNPs and DELLY structural-variant (SV) calls.

The Battenberg workflow also:

- suggests alternative purity and ploidy refits;
- produces per-chromosome and genome-wide B-allele frequency (BAF) and log R plots with [BoutrosLab Plotting General](https://github.com/TheBoutrosLab/package-BoutrosLab-plotting-general); and
- extracts CNA signatures with [SigProfilerExtractor](https://github.com/SigProfilerSuite/SigProfilerExtractor).

The pipeline supports local execution and Slurm-based HPC execution using Docker, Apptainer, or Singularity containers.

## How to run

**Requirements**: Currently supported Nextflow versions: `25.10.5` (requires Java 17 or later)

The pipeline must be run with exactly one tumour BAM and one matched normal BAM. Each BAM must contain a single sample identifier in its read-group `SM` tags, and the two BAMs must have different identifiers.

DELLY requires coordinate-sorted, indexed, duplicate-marked whole-genome BAMs for both samples.

1. Copy and edit the example [configuration file](config/template.config).
2. Copy and edit the example [input YAML](input/input-call-sCNA.yaml), or the [example with DELLY's optional files](input/input-call-sCNA-with-delly.yaml).
3. Run the pipeline:

```bash
nextflow run /path/to/pipeline-call-sCNA/main.nf \
    -config /path/to/sample.config \
    -params-file /path/to/input-call-sCNA.yaml
```

Add `-profile docker`, `-profile apptainer`, or `-profile singularity` to select a container runtime explicitly. The default `standard` profile uses Docker.

## Flow diagram

![call-sCNA flow diagram](docs/call-sCNA.svg)

## Pipeline steps

### 1. Validate inputs

PipeVal validates the input BAMs and records process-specific command logs. BAM and reference indexes are discovered automatically where supported.

### 2. Call sCNAs with CNV_FACETS

CNV_FACETS uses the tumour/normal BAM pair and a dbSNP VCF to calculate allele counts and call allele-specific copy-number changes. An optional target BED restricts analysis for targeted sequencing. The workflow publishes a compressed VCF and index, allele counts, and diagnostic plots.

Key parameters include mapping and base-quality thresholds, normal-depth limits, segmentation critical values, SNP spacing, and random seed. See [CNV_FACETS configuration](#cnv_facets-configuration).

### 3. Call clonal and subclonal CNAs with Battenberg

Battenberg uses the tumour/normal BAM pair, sample sex, and a mounted Battenberg reference bundle to estimate purity, ploidy, and clonal or subclonal copy-number states. The workflow publishes the copy-number profile, purity/ploidy results, BAF and log R data, and diagnostic plots.

The pipeline then validates Battenberg's default refit suggestions and may publish a custom refit suggestion constrained by the configured purity and ploidy ranges.

### 4. Generate BAF and log R plots

For both tumour and normal samples, BoutrosLab Plotting General generates:

- per-chromosome BAF and log R plots; and
- genome-wide BAF and log R plots using either serial index or genomic-position scaling.

### 5. Extract CNA signatures

The Battenberg copy-number profile is converted to SigProfilerExtractor segmentation input. SigProfilerExtractor then generates the CNV48 matrix, extracted signatures, COSMIC templates, seeds, and job metadata.

### 6. Call sCNAs with DELLY

DELLY discovers copy-number variants from tumour read depth and genotypes the same sites in the matched normal. BCFtools merges the two samples, DELLY's somatic filter keeps the variants that differ from the normal, and BCFtools converts the result to an indexed VCF. Optional germline SNPs or common SNP sites enable purity and ploidy fitting, and optional DELLY SV calls inform segmentation. DELLY runs independently of the other callers. See [DELLY configuration](#delly-configuration).

## Inputs

### Input YAML

| Field | Type | Required | Description |
|:------|:-----|:---------|:------------|
| `patient_id` | string | yes | Patient identifier. |
| `input.BAM.normal` | list of paths | yes | Exactly one matched-normal BAM. |
| `input.BAM.tumor` | list of paths | yes | Exactly one tumour BAM. |
| `input.germline_snp_calls` | path | no | Germline calls containing the matched normal, such as a filtered SNV VCF from `pipeline-call-gSNP`. Used by DELLY. |
| `input.delly_sv_calls` | path | no | Somatic DELLY SV calls for this tumour/normal pair, such as the final calls from `pipeline-call-sSV`. Used by DELLY. |

```yaml
---
patient_id: "patient_id"
input:
  BAM:
    normal:
      - "/absolute/path/to/normal.bam"
    tumor:
      - "/absolute/path/to/tumor.bam"
```

Sample identifiers are read from the BAM headers; they are not specified separately in the YAML. BAM indexes must be available alongside the BAMs using a supported index filename.

DELLY's optional files sit directly under `input`, alongside `BAM`. Each takes one absolute path as a string, not a list:

```yaml
---
patient_id: "patient_id"
input:
  BAM:
    normal:
      - "/absolute/path/to/normal.bam"
    tumor:
      - "/absolute/path/to/tumor.bam"
  germline_snp_calls: "/absolute/path/to/germline-SNP.vcf.gz"
  delly_sv_calls: "/absolute/path/to/somatic-DELLY-SV.bcf"
```

Omit either key to run without that file. Give a sorted, BGZF-compressed `.vcf.gz` with a `.tbi` or `.csi` index beside it, or a `.bcf` with a `.csi` index beside it. The files must use the same reference build and contig names as the BAMs. The normal is selected from the germline calls by its BAM sample identifier. A sites-only population SNP file has no normal genotypes; give it as [`delly_common_snp_sites`](#delly-configuration) instead.

## Configuration

The complete example is in [config/template.config](config/template.config), and validation rules are defined in [config/schema.yaml](config/schema.yaml).

### General configuration

| Parameter | Type | Required | Description |
|:----------|:-----|:---------|:------------|
| `dataset_id` | string | yes | Dataset identifier used in standardized output filenames. |
| `genome_build` | string | yes | Input genome build: `GRCh37` or `GRCh38`. Default: `GRCh38`. |
| `algorithm` | list | yes | Callers to run. Accepted values are `Battenberg`, `cnv_facets`, and `Delly`; values are case-sensitive. |
| `target_bed` | path | no | Target-region BED. Applied only to CNV_FACETS. |
| `output_dir` | path | yes | Base output directory. |
| `work_dir` | path | no | Nextflow work directory. Fast storage with sufficient capacity is recommended. |
| `save_intermediate_files` | boolean | yes | Retain configured intermediate outputs. Default: `false`. |
| `apptainer_library` | path | no | Readable directory containing existing Apptainer images. |
| `apptainer_cache` | path | no | Writable Apptainer image-cache directory. |
| `singularity_library` | path | no | Readable directory containing existing Singularity images. |
| `singularity_cache` | path | no | Writable Singularity image-cache directory. |

### Battenberg configuration

| Parameter | Type | Required | Description |
|:----------|:-----|:---------|:------------|
| `genetic_sex` | string | yes | `XY` or `XX`; translated to `male` or `female`, respectively, for Battenberg and DELLY. |
| `battenberg_reference` | path | yes | Battenberg reference-bundle directory mounted inside the Battenberg container. |
| `min_rho` | number | yes | Minimum tumour purity. Default: `0.1`. |
| `max_rho` | number | yes | Maximum tumour purity. Default: `1.0`. |
| `min_psi` | number | yes | Minimum tumour ploidy. Default: `1.6`. |
| `max_psi` | number | yes | Maximum tumour ploidy. Default: `4.8`. |
| `min_goodness_of_fit` | number | yes | Minimum accepted purity/ploidy goodness of fit. Default: `0.63`. |
| `balanced_threshold` | number | yes | BAF threshold beyond which a locus is considered uninformative. Default: `0.51`. |
| `min_normal_depth` | integer | yes | Minimum matched-normal depth for a SNP. Default: `10`. |
| `min_base_qual` | integer | yes | Minimum base quality for allele counting. Default: `20`. |
| `min_map_qual` | integer | yes | Minimum mapping quality for allele counting. Default: `35`. |
| `save_battenberg_intermediate_files` | boolean | yes | Publish Battenberg's `intermediate/` directory, with `.txt` and `.tab` files compressed as `.txt.gz` and `.tab.gz`. Independent of `save_intermediate_files`. Default: `true`. |

Battenberg intermediate files are published by default. To skip them, set `save_battenberg_intermediate_files = false`; `save_intermediate_files` has no effect on them.

```groovy
params {
    save_battenberg_intermediate_files = false
}
```

### CNV_FACETS configuration

| Parameter | Type | Required | Description |
|:----------|:-----|:---------|:------------|
| `dbSNP_file` | path | yes | Indexed dbSNP VCF containing germline SNP loci. |
| `snp_mapq` | integer | yes | Minimum mapping quality. Default: `1`. |
| `snp_baq` | integer | yes | Minimum base quality. Default: `30`. |
| `depth` | pair of numbers | yes | Minimum and maximum matched-normal depth. Default: `[25, 2500]`. |
| `cval` | pair of numbers | yes | Pre-processing and processing segmentation critical values. Default: `[25, 400]`. |
| `nbhdsnp` | integer | yes | SNP-spacing interval used to reduce serial correlation. Default: `250`. |
| `rnd_seed` | integer | yes | Random-number seed. Default: `0`. |
| `no_cov_plot` | boolean | yes | Suppress the CNV_FACETS coverage plot. Default: `true`. |
| `snp_count_orphans` | boolean | yes | Count anomalous read pairs. Default: `true`. |

### DELLY configuration

DELLY requires whole-genome data. `target_bed` and `exome` do not apply to it, and the pipeline warns when either is set alongside DELLY.

| Parameter | Type | Required | Description |
|:----------|:-----|:---------|:------------|
| `reference_fasta` | path | yes | Uncompressed genome FASTA matching `genome_build`, with its `.fai` index beside it. |
| `delly_cnv_exclude_map` | path | yes | [DELLY CNV exclusion map](https://gear-genomics.embl.de/data/delly/) for the genome build, such as `human.GRCh38.map.excl.tsv.gz`. The SV exclusion list used for SV calling cannot replace it. |
| `delly_common_snp_sites` | path | no | Indexed BCF of common biallelic SNP sites, with its `.csi` index beside it, such as DELLY's `snv.hg38.bcf` for GRCh38. Used when no germline SNPs are usable. |
| `delly_tumor_ploidy` | number | no | Copy number DELLY gives its reference coverage; greater than 0. Turns off automatic fitting. See [Purity and ploidy](#purity-and-ploidy). |
| `delly_tumor_purity` | number | no | Fraction of tumour cells, from `0.1` to `1`. Replaces automatic purity fitting. |

#### SNP sites

DELLY uses one SNP file for both samples, chosen as follows:

| `input.germline_snp_calls` | `delly_common_snp_sites` | SNP file passed to DELLY |
|:---------------------------|:-------------------------|:-------------------------|
| Given, with usable SNPs | Either | Heterozygous SNPs prepared from the normal |
| Given, no usable SNPs | Given | Common SNP sites |
| Given, no usable SNPs | Not given | None |
| Not given | Given | Common SNP sites |
| Not given | Not given | None |

Use germline calls with high-confidence genotypes in the matched normal. The pipeline keeps biallelic SNPs with a site-level `PASS` and a heterozygous genotype in the normal. It does not filter on genotype quality (`GQ`) or the sample-level filter (`FT`).

The pipeline records the retained SNP count in the process log. When none remain, it warns in the Nextflow log and falls back as the table shows.

#### Input combinations

In this table, `sites.bcf` is the SNP file chosen above, `sv.bcf` is an indexed copy of `input.delly_sv_calls`, and `<fit>` stands for the [purity and ploidy arguments](#purity-and-ploidy).

| Supplied files | Tumour discovery | Matched-normal genotyping |
|:---------------|:-----------------|:--------------------------|
| Neither | `<fit>` | `-v tumor.bcf` |
| SNP sites | `<fit> -b sites.bcf` | `-v tumor.bcf -b sites.bcf` |
| DELLY SVs | `<fit> -s sv.bcf` | `-v tumor.bcf` |
| Both | `<fit> -b sites.bcf -s sv.bcf` | `-v tumor.bcf -b sites.bcf` |

Both commands also receive the FASTA, the CNV exclusion map and the sex.

#### Purity and ploidy

Both settings apply to tumour discovery only. DELLY fits only when given `-y auto`.

| `delly_tumor_ploidy` | `delly_tumor_purity` | `<fit>` with SNP sites | `<fit>` without SNP sites |
|:---------------------|:---------------------|:-----------------------|:--------------------------|
| Not set | Not set | `-y auto`: fit purity and ploidy | Empty: purity 1, ploidy 2 |
| Not set | Set | `-y auto -p <purity>`: fit ploidy only | `-p <purity>`: ploidy 2 |
| Set | Not set | `-y <ploidy>`: no fitting, purity 1 | `-y <ploidy>`: purity 1 |
| Set | Set | `-y <ploidy> -p <purity>`: no fitting | `-y <ploidy> -p <purity>` |

See [DELLY limitations](#delly-limitations) for choosing the values.

#### DELLY limitations

Without SNPs, DELLY defaults to tumour purity 1 and ploidy 2, even when you supply SVs. Assuming purity 1 can reduce sensitivity in impure tumours. If no germline SNPs pass and no common SNP sites are configured, the warning lists both defaults. Any `delly_tumor_purity` or `delly_tumor_ploidy` set in config still takes precedence.

With SNPs, review the retained count and fit messages. Sparse coverage can yield unreliable estimates even when the task succeeds.

Automatic fitting keeps the lowest ploidy that fits nearly as well as the best, so it can underestimate the ploidy of aneuploid tumours. The pipeline warns when the fitted ploidy is below 1.5, which calls most of the genome a single copy. Compare DELLY's copy numbers with another caller's in the same regions, and set `delly_tumor_ploidy` and `delly_tumor_purity` when they disagree. Another caller's purity carries over directly, but its ploidy does not. DELLY's ploidy is the copy number it gives its reference coverage, taken from windows near the median coverage, not the genome-average copy number. Set it to the other caller's copy number in the regions where the log R in DELLY's [tumour coverage file](#delly-outputs) is near 0. A set ploidy turns fitting off and leaves the purity at 1 unless the purity is also set.

The published CNV exclusion maps exclude chrY and the mitochondrial genome entirely, so DELLY reports no CNVs on either, including for `XY` samples. Use the map and common SNP sites built for your reference.

### Plot configuration

| Parameter | Type | Required | Description |
|:----------|:-----|:---------|:------------|
| `position_scale` | string | yes | Genome-wide plot scale: `index` or `genome-position`. Default: `genome-position`. |
| `bpg_plot_resolution` | integer | yes | Plot resolution in DPI. Default: `200`. |
| `reference_dict` | path | yes | Sequence dictionary used to obtain chromosome lengths. |

### CNA-signature configuration

| Parameter | Type | Default | Description |
|:----------|:-----|:--------|:------------|
| `context_type` | string | `default` | Mutation context passed to SigProfilerExtractor. |
| `exome` | boolean | `false` | Enable exome-normalized signature analysis. |
| `min_max_signatures` | pair of numbers | `[1, 25]` | Minimum and maximum signature ranks. |
| `nmf_replicates` | integer | `100` | NMF replicates per rank. |
| `resample` | boolean | `true` | Resample samples with Poisson noise. |
| `seeds` | string | `random` | Seed mode or path to a previous `Seeds.txt`. |
| `matrix_normalization` | string | `gmm` | One of `gmm`, `log2`, `custom`, or `none`. |
| `nmf_init` | string | `random` | NMF initialization method. |
| `precision` | string | `single` | `single` or `double`. |
| `min_max_nmf_iterations` | pair of numbers | `[10000, 1000000]` | Minimum and maximum NMF iterations. |
| `nmf_test_cov` | integer | `10000` | Iterations between convergence checks. |
| `nmf_tolerance` | number | `1e-15` | NMF convergence tolerance. |
| `gpu` | boolean | `false` | Use GPU execution when available. |
| `batch_size` | integer | `1` | NMF replicates assigned per CPU during GPU execution. |
| `stability` | number | `0.8` | Average-stability cutoff. |
| `min_stability` | number | `0.2` | Minimum-stability cutoff. |
| `combined_stability` | number | `1.0` | Combined-stability cutoff. |
| `allow_stability_drop` | boolean | `false` | Allow solutions after a stability drop. |
| `cosmic_version` | number | `3.4` | COSMIC reference-signature version. |
| `make_decomposition_plots` | boolean | `true` | Generate de novo-to-COSMIC decomposition plots. |
| `collapse_to_SBS96` | boolean | `true` | Collapse SBS288 and SBS1536 signatures to SBS96 for decomposition. |
| `get_all_signature_matrices` | boolean | `false` | Retain W and H matrices from all NMF iterations. |
| `export_probabilities` | boolean | `true` | Export the signature probability matrix. |

### Resource overrides

Default process resources are defined in [config/resources.json](config/resources.json). Use `base_resource_update` to multiply the memory or CPU allocation for selected processes:

```nextflow
base_resource_update {
    memory = [
        [[], 2],
        [['call_SubclonalCopyNumber_Battenberg'], 1.5]
    ]
    cpus = [
        [['call_cnv_facets'], 2]
    ]
}
```

An empty process list applies the multiplier to every process. Updates are applied in the order listed.

## Outputs

Results are written below:

```text
<output_dir>/call-sCNA-<pipeline_version>/<tumour_id>/
├── CNV_FACETS-<version>/
│   └── output/
├── Battenberg-<version>/
│   ├── output/
│   ├── QC/
│   │   ├── call_SubclonalCopyNumber_Battenberg/
│   │   ├── plot_BAFLogR_BPG/
│   │   ├── prepare_CNASignaturesInput_Battenberg/
│   │   └── extract_CNASignatures_SigProfilerExtractor/
│   └── intermediate/    # omitted when save_battenberg_intermediate_files = false
│       ├── call_SubclonalCopyNumber_Battenberg/
│       └── compress_intermediates_Battenberg/
├── DELLY-<version>/
│   ├── output/
│   ├── QC/
│   │   └── call_sCNA_Delly/
│   └── intermediate/    # only when save_intermediate_files = true
│       ├── prepare_gSNP_BCFtools/
│       ├── prepare_sSV_BCFtools/
│       ├── call_sCNA_Delly/
│       ├── genotype_sCNA_Delly/
│       └── merge_sCNA_BCFtools/
├── validation/
└── log-call-sCNA-<version>-<timestamp>/
```

### CNV_FACETS outputs

| Output | Description |
|:-------|:------------|
| `*.vcf.gz` and `*.vcf.gz.tbi` | Allele-specific sCNA calls and tabix index. |
| `*.csv.gz` | Per-SNP allele counts. |
| `*.cnv.png` | Genome-wide copy-number plot. |
| `*.spider.pdf` | Diagnostic purity/ploidy fit plot. |
| `*.sha512` | SHA-512 checksum for the primary VCF and index. |

### Battenberg outputs

Published names start with `Battenberg-<version>_<dataset_id>_<tumour_id>`, shown as `P` below. Underscores in the rest of Battenberg's filename become hyphens. Files under `QC/` and `intermediate/` are grouped in a directory named after the process that published them.

| Directory | Output | Description |
|:----------|:-------|:------------|
| `output/` | `P_subclones.txt` | Clonal and subclonal copy-number profile. |
| `output/` | `P_subclones.txt.sha512` | SHA-512 checksum for the subclones file. |
| `output/` | `P_rho-and-psi.txt`, `P_cellularity-ploidy.txt` | Purity and ploidy estimates. |
| `output/` | `P_refit-suggestion.txt` | Battenberg's default refit suggestion. |
| `output/` | `P_custom-refit-suggestion.txt` | Optional refit suggestion constrained by the configured ranges. |
| `output/` | `P_BattenbergProfile-*.png`, `P_subclones-chr*.png` | Genome-wide and per-chromosome copy-number profiles. |
| `output/` | `P_distance.png`, `P_second-distance.png` | Purity/ploidy solution plots. |
| `QC/call_SubclonalCopyNumber_Battenberg/` | `P_<tumour_id>.tumour.png`, `P_<tumour_id>.germline.png`, `P_coverage.png`, `P_alleleratio.png`, `P_totalcn-chrom-plot.png` | Battenberg diagnostic plots. |
| `intermediate/compress_intermediates_Battenberg/` | `P_*.tab.gz` | Tumour and normal BAF, log R and allele-count data. |
| `intermediate/compress_intermediates_Battenberg/` | `P_*.txt.gz` | Allele frequencies, imputation, phasing, segmentation and intermediate-fit data for investigation or refitting. |
| `intermediate/call_SubclonalCopyNumber_Battenberg/` | Remaining `P_*.png` | Phasing, segmentation and intermediate-fit plots. |

Files in `output/` and `QC/` are always published. `intermediate/` is published unless `save_battenberg_intermediate_files = false`.

Text files under `intermediate/` are compressed with gzip level 9. PNGs are published unchanged. For refitting tools that need plain files, decompress the tables into a separate directory:

```bash
mkdir refit
for table in intermediate/compress_intermediates_Battenberg/*.gz; do
    gzip -dc -- "$table" > "refit/$(basename "${table%.gz}")"
done
```

See the [Battenberg output documentation](https://github.com/Wedge-lab/battenberg#description-of-the-output) for details.

### QC and CNA-signature outputs

| Directory under `QC/` | Output | Description |
|:----------------------|:-------|:------------|
| `plot_BAFLogR_BPG/` | `*BAF*.png`, `*LogR*.png` | Per-chromosome and genome-wide BAF/log R plots. |
| `prepare_CNASignaturesInput_Battenberg/` | `*seg_input.txt` | Battenberg segmentation input prepared for SigProfilerExtractor. |
| `extract_CNASignatures_SigProfilerExtractor/` | `*BATTENBERG.CNV48.matrix.tsv` | CNV48 count matrix. |
| `extract_CNASignatures_SigProfilerExtractor/` | `*CNV48/` | SigProfilerExtractor CNA-signature results. |
| `extract_CNASignatures_SigProfilerExtractor/` | `*CosmicTemplates/` | COSMIC reference templates used during decomposition. |
| `extract_CNASignatures_SigProfilerExtractor/` | `*JOB_METADATA.txt` | SigProfilerExtractor run metadata. |
| `extract_CNASignatures_SigProfilerExtractor/` | `*Seeds.txt` | Random seeds used by SigProfilerExtractor. |

Pipeline validation, process logs, parameters, Nextflow trace, timeline, and execution report are stored in the validation and timestamped log directories.

### DELLY outputs

Published names start with `DELLY-<version>_<dataset_id>_<tumour_id>_sCNA`, shown as `P` below. The prepared evidence uses `prepared-for-DELLY-CNV` in place of `sCNA`, shown as `E`.

| Directory | Output | Description |
|:----------|:-------|:------------|
| `output/` | `P.bcf`, `P.bcf.csi` | Somatic CNVs that pass DELLY's somatic filter, with tumour and normal genotypes. |
| `output/` | `P.vcf.gz`, `P.vcf.gz.tbi` | The same records as a compressed, indexed VCF. |
| `output/` | `*.sha512` | SHA-512 checksum for each file above. |
| `QC/call_sCNA_Delly/` | `P_tumor.cov.gz`, `P_tumor.seg.bed` | Tumour coverage per window, with log R and copy number, and the tumour segmentation, across the whole genome before matched-normal filtering. |
| `intermediate/prepare_gSNP_BCFtools/` | `E_sites.bcf`, `E_sites.bcf.csi` | Heterozygous SNPs prepared from the matched normal. |
| `intermediate/prepare_sSV_BCFtools/` | `E_sv.bcf`, `E_sv.bcf.csi` | SV calls converted to an indexed BCF. |
| `intermediate/call_sCNA_Delly/` | `P_tumor.bcf`, `P_tumor.bcf.csi` | Tumour CNVs before matched-normal filtering. |
| `intermediate/genotype_sCNA_Delly/` | `P_control.bcf`, `P_control.bcf.csi` | Tumour CNVs genotyped in the matched normal. |
| `intermediate/merge_sCNA_BCFtools/` | `P_paired.bcf`, `P_paired.bcf.csi`, `P_samples.tsv` | Merged tumour and normal calls, and the sample sheet for DELLY's filter. |

`output/` and `QC/` are always published, and an empty somatic call set is a valid result. `intermediate/` is published only with `save_intermediate_files = true`, and each prepared-evidence directory only when its input is given. The retained SNP count is in the `prepare_gSNP_BCFtools` process log, and SNP fallbacks and low fitted ploidies are reported on the Nextflow log.

## Profiles

Select a container runtime with the Nextflow `-profile` option:

- `standard` or `docker`: Docker
- `apptainer`: Apptainer
- `singularity`: Singularity

## References

1. [FACETS](https://github.com/mskcc/facets)
2. [CNV_FACETS](https://github.com/dariober/cnv_facets)
3. [Battenberg](https://github.com/Wedge-lab/battenberg)
4. [BoutrosLab Plotting General](https://github.com/TheBoutrosLab/package-BoutrosLab-plotting-general)
5. [SigProfilerExtractor](https://github.com/SigProfilerSuite/SigProfilerExtractor)
6. [DELLY](https://github.com/dellytools/delly)
7. [BCFtools](https://samtools.github.io/bcftools/)

## Discussions

- Use the [issue tracker](https://github.com/TheBoutrosLab/pipeline-call-sCNA/issues) for bug reports and enhancement requests.
- Use [GitHub Discussions](https://github.com/TheBoutrosLab/pipeline-call-sCNA/discussions) for general questions.
- Proposed code changes are welcome through [pull requests](https://github.com/TheBoutrosLab/pipeline-call-sCNA/pulls).

## Contributors

See the repository's [contributors](https://github.com/TheBoutrosLab/pipeline-call-sCNA/graphs/contributors).

## License

Authors: Yash Patel

call-sCNA is licensed under the GNU General Public License version 2. See [LICENSE](LICENSE) for the full terms.

Copyright (C) 2026 Sanford Burnham Prebys Medical Discovery Institute ("Boutros Lab")

This program is free software; you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation; either version 2 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
