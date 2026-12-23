#!/usr/bin/env nextflow

log.info """\
------------------------------------
        D E L L Y
------------------------------------
Docker Images:
- docker_image_delly: ${params.docker_image_delly}
"""

include { generate_standard_filename } from '../external/pipeline-Nextflow-module/modules/common/generate_standardized_filename/main.nf'

/**
* Discover somatic copy-number variants in the tumour from read depth.
* SNP sites, when given, enable purity and ploidy fitting. A set tumor ploidy or purity replaces fitting
* of that value, and a set ploidy turns fitting off. SV calls, when given, inform segmentation.
* DELLY's messages are also kept in delly-cnv.log, from which the fitted ploidy is read; it is
* empty when DELLY did not fit.
*
* The SNP and SV evidence are staged in their own directories, because the common SNP sites keep
* their original name and could otherwise collide with a task file.
*/
process call_sCNA_Delly {
    container params.docker_image_delly

    tag "${tumor_id}-${normal_id}"

    publishDir "${META.workflow_output_dir}/QC/${task.process.split(':')[-1]}",
        pattern: "tumor.{cov.gz,seg.bed}",
        mode: "copy",
        saveAs: { "${output_filename}_${file(it).getName()}" },
        failOnError: false

    publishDir "${META.workflow_output_dir}/intermediate/${task.process.split(':')[-1]}",
        enabled: params.save_intermediate_files,
        pattern: "tumor.bcf*",
        mode: "copy",
        saveAs: { "${output_filename}_${file(it).getName()}" },
        failOnError: false

    ext log_dir_suffix: { "-${tumor_id}-${normal_id}" }

    input:
        val(META)
        tuple val(tumor_id), path(tumor_bam), path(tumor_bam_index), val(normal_id)
        tuple path(reference_fasta), path(reference_fasta_index)
        path(cnv_exclude_map)
        val(sex)
        path(snp_sites, stageAs: 'snp_sites/*')
        path(sv_calls, stageAs: 'sv_calls/*')

    output:
        tuple path('tumor.bcf'), path('tumor.bcf.csi'), emit: tumor_cnv
        path('tumor.cov.gz'), emit: coverage
        path('tumor.seg.bed'), emit: segmentation
        tuple val(tumor_id), env('fit_ploidy'), emit: fit_ploidy

    script:
    output_filename = generate_standard_filename(
        "DELLY-${params.delly_version}",
        params.dataset_id,
        tumor_id,
        [additional_information: 'sCNA']
    )

    snp_file = snp_sites.find { !it.name.endsWith('.csi') }
    sv_file = sv_calls.find { !it.name.endsWith('.csi') }
    ploidy_arg = params.containsKey('delly_tumor_ploidy')
        ? "-y ${params.delly_tumor_ploidy}"
        : (snp_file ? '-y auto' : '')
    purity_arg = params.containsKey('delly_tumor_purity') ? "-p ${params.delly_tumor_purity}" : ''
    snp_args = snp_file ? "-b \"${snp_file}\"" : ''
    sv_args = sv_file ? "-s \"${sv_file}\"" : ''

    """
    set -euo pipefail

    delly cnv \
        -m somatic \
        -g "${reference_fasta}" \
        -x "${cnv_exclude_map}" \
        --sex ${sex} \
        ${ploidy_arg} \
        ${purity_arg} \
        ${snp_args} \
        ${sv_args} \
        -c tumor.cov.gz \
        -u tumor.seg.bed \
        -o tumor.bcf \
        "${tumor_bam}" \
        2>&1 | tee delly-cnv.log

    fit_ploidy=\$(sed -n 's|.*Purity/ploidy fit: .*, ploidy ||p' delly-cnv.log)
    """
}

/**
* Genotype the tumour copy-number variants in the matched normal.
*/
process genotype_sCNA_Delly {
    container params.docker_image_delly

    tag "${tumor_id}-${normal_id}"

    publishDir "${META.workflow_output_dir}/intermediate/${task.process.split(':')[-1]}",
        enabled: params.save_intermediate_files,
        pattern: "control.bcf*",
        mode: "copy",
        saveAs: { "${output_filename}_${file(it).getName()}" },
        failOnError: false

    ext log_dir_suffix: { "-${tumor_id}-${normal_id}" }

    input:
        val(META)
        tuple val(tumor_id), val(normal_id), path(normal_bam), path(normal_bam_index)
        tuple path(reference_fasta), path(reference_fasta_index)
        path(cnv_exclude_map)
        val(sex)
        tuple path(tumor_cnv), path(tumor_cnv_index)
        path(snp_sites, stageAs: 'snp_sites/*')

    output:
        tuple path('control.bcf'), path('control.bcf.csi'), emit: control_cnv

    script:
    output_filename = generate_standard_filename(
        "DELLY-${params.delly_version}",
        params.dataset_id,
        tumor_id,
        [additional_information: 'sCNA']
    )

    snp_file = snp_sites.find { !it.name.endsWith('.csi') }
    snp_args = snp_file ? "-b \"${snp_file}\"" : ''

    """
    set -euo pipefail

    delly cnv \
        -m somatic \
        -g "${reference_fasta}" \
        -x "${cnv_exclude_map}" \
        --sex ${sex} \
        -v "${tumor_cnv}" \
        ${snp_args} \
        -o control.bcf \
        "${normal_bam}"
    """
}

/**
* Keep the somatic copy-number variants that pass DELLY's somatic filter.
*/
process filter_sCNA_Delly {
    container params.docker_image_delly

    tag "${tumor_id}-${normal_id}"

    publishDir "${META.workflow_output_dir}/output",
        pattern: "${output_filename}.bcf*",
        mode: "copy",
        failOnError: false

    ext log_dir_suffix: { "-${tumor_id}-${normal_id}" }

    input:
        val(META)
        tuple val(tumor_id), val(normal_id)
        tuple path(paired_cnv), path(paired_cnv_index)
        path(sample_sheet)

    output:
        tuple path("${output_filename}.bcf"), path("${output_filename}.bcf.csi"), emit: somatic_cnv

    script:
    output_filename = generate_standard_filename(
        "DELLY-${params.delly_version}",
        params.dataset_id,
        tumor_id,
        [additional_information: 'sCNA']
    )

    """
    set -euo pipefail

    delly filter \
        -p \
        -f somatic \
        -s "${sample_sheet}" \
        -o "${output_filename}.bcf" \
        "${paired_cnv}"
    """
}
