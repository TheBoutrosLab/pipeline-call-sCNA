#!/usr/bin/env nextflow

log.info """\
------------------------------------
        D E L L Y  B C F T O O L S
------------------------------------
Docker Images:
- docker_image_bcftools: ${params.docker_image_bcftools}
"""

include { generate_standard_filename } from '../external/pipeline-Nextflow-module/modules/common/generate_standardized_filename/main.nf'

/**
* Select PASS biallelic SNPs heterozygous in the matched normal from the supplied germline calls.
* Emits the number of sites kept, so that the workflow can fall back to the common SNP sites when it is zero.
*
* The supplied file is staged in its own directory so that a file named sites.bcf cannot be overwritten.
*/
process prepare_gSNP_BCFtools {
    container params.docker_image_bcftools

    tag "${tumor_id}-${normal_id}"

    publishDir "${META.workflow_output_dir}/intermediate/${task.process.split(':')[-1]}",
        enabled: params.save_intermediate_files,
        pattern: "sites.bcf*",
        mode: "copy",
        saveAs: { "${output_filename}_${file(it).getName()}" },
        failOnError: false

    ext log_dir_suffix: { "-${tumor_id}-${normal_id}" }

    input:
        val(META)
        tuple val(tumor_id), val(normal_id)
        tuple path(calls, stageAs: 'germline_snp_calls/*'), path(calls_index, stageAs: 'germline_snp_calls/*')

    output:
        tuple path('sites.bcf'), path('sites.bcf.csi'), env('retained'), emit: sites

    script:
    output_filename = generate_standard_filename(
        "DELLY-${params.delly_version}",
        params.dataset_id,
        tumor_id,
        [additional_information: 'prepared-for-DELLY-CNV']
    )

    """
    set -euo pipefail

    # Fails on a missing or broken index
    bcftools index --stats "${calls}" > /dev/null

    bcftools view -s "${normal_id}" -Ou "${calls}" \
        | bcftools view -f PASS -m2 -M2 -v snps -g het -Ob -o sites.bcf
    bcftools index sites.bcf

    retained=\$(bcftools index --nrecords sites.bcf)
    echo "input.germline_snp_calls: retained \${retained} PASS biallelic SNPs heterozygous in the matched normal ${normal_id}."
    if [ "\${retained}" -gt 0 ]; then
        echo "WARNING: DELLY's automatic purity and ploidy fitting needs roughly 30 usable SNPs per window." \
            "Sparse or clustered SNPs can give unreliable estimates even when the task succeeds. Review DELLY's fit messages."
    fi
    """
}

/**
* Convert the supplied DELLY SV calls to an indexed BCF.
*
* The supplied file is staged in its own directory so that a file named sv.bcf cannot be overwritten.
*/
process prepare_sSV_BCFtools {
    container params.docker_image_bcftools

    tag "${tumor_id}-${normal_id}"

    publishDir "${META.workflow_output_dir}/intermediate/${task.process.split(':')[-1]}",
        enabled: params.save_intermediate_files,
        pattern: "sv.bcf*",
        mode: "copy",
        saveAs: { "${output_filename}_${file(it).getName()}" },
        failOnError: false

    ext log_dir_suffix: { "-${tumor_id}-${normal_id}" }

    input:
        val(META)
        tuple val(tumor_id), val(normal_id)
        tuple path(calls, stageAs: 'delly_sv_calls/*'), path(calls_index, stageAs: 'delly_sv_calls/*')

    output:
        tuple path('sv.bcf'), path('sv.bcf.csi'), emit: sv

    script:
    output_filename = generate_standard_filename(
        "DELLY-${params.delly_version}",
        params.dataset_id,
        tumor_id,
        [additional_information: 'prepared-for-DELLY-CNV']
    )

    """
    set -euo pipefail

    # Fails on a missing or broken index
    bcftools index --stats "${calls}" > /dev/null

    bcftools view -Ob -o sv.bcf "${calls}"
    bcftools index sv.bcf
    """
}

/**
* Merge the tumour and control copy-number calls by variant ID, tumour first,
* and write the sample sheet that DELLY's somatic filter reads.
*/
process merge_sCNA_BCFtools {
    container params.docker_image_bcftools

    tag "${tumor_id}-${normal_id}"

    publishDir "${META.workflow_output_dir}/intermediate/${task.process.split(':')[-1]}",
        enabled: params.save_intermediate_files,
        pattern: "{paired.bcf*,samples.tsv}",
        mode: "copy",
        saveAs: { "${output_filename}_${file(it).getName()}" },
        failOnError: false

    ext log_dir_suffix: { "-${tumor_id}-${normal_id}" }

    input:
        val(META)
        tuple val(tumor_id), val(normal_id)
        tuple path(tumor_cnv), path(tumor_cnv_index)
        tuple path(control_cnv), path(control_cnv_index)

    output:
        tuple path('paired.bcf'), path('paired.bcf.csi'), emit: paired_cnv
        path('samples.tsv'), emit: sample_sheet

    script:
    output_filename = generate_standard_filename(
        "DELLY-${params.delly_version}",
        params.dataset_id,
        tumor_id,
        [additional_information: 'sCNA']
    )

    """
    set -euo pipefail

    bcftools merge -m id -Ob -o paired.bcf "${tumor_cnv}" "${control_cnv}"
    bcftools index paired.bcf

    printf '%s\\ttumor\\n%s\\tcontrol\\n' "${tumor_id}" "${normal_id}" > samples.tsv
    """
}

/**
* Convert the filtered somatic copy-number calls to a TBI-indexed VCF.
*/
process convert_sCNA_BCFtools {
    container params.docker_image_bcftools

    tag "${tumor_id}-${normal_id}"

    publishDir "${META.workflow_output_dir}/output",
        pattern: "${output_filename}.vcf.gz*",
        mode: "copy",
        failOnError: false

    ext log_dir_suffix: { "-${tumor_id}-${normal_id}" }

    input:
        val(META)
        tuple val(tumor_id), val(normal_id)
        tuple path(somatic_cnv), path(somatic_cnv_index)

    output:
        tuple path("${output_filename}.vcf.gz"), path("${output_filename}.vcf.gz.tbi"), emit: somatic_cnv_vcf

    script:
    output_filename = generate_standard_filename(
        "DELLY-${params.delly_version}",
        params.dataset_id,
        tumor_id,
        [additional_information: 'sCNA']
    )

    """
    set -euo pipefail

    bcftools view -Oz -o "${output_filename}.vcf.gz" "${somatic_cnv}"
    bcftools index -t "${output_filename}.vcf.gz"
    """
}
