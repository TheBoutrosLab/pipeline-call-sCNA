#!/usr/bin/env nextflow

log.info """\
------------------------------------
        B A T T E N B E R G
------------------------------------
Docker Images:
- docker_image_battenberg: ${params.docker_image_battenberg}
"""

include { generate_standard_filename; sanitize_string } from '../external/pipeline-Nextflow-module/modules/common/generate_standardized_filename/main.nf'
include { battenberg_output_dir } from './battenberg_output_dir'

/**
* Call somatic subclonal copy-number variants with Battenberg.
*/
process call_SubclonalCopyNumber_Battenberg {
    container params.docker_image_battenberg

    tag "${tumor_id}-${normal_id}"

    publishDir "${META.workflow_output_dir}",
        pattern: "*.{txt,tab,png}",
        mode: "copy",
        saveAs: {
            def basename = file(it).getName()
            def output_dir = battenberg_output_dir(basename, params.save_battenberg_intermediate_files)
            if (output_dir == null) {
                return null
            }
            def published_name = !(basename.endsWith("${output_filename}_subclones.txt")) ? \
                "${output_filename}_${sanitize_string(basename.replace("${tumor_id}_", ""))}" : \
                    "${output_filename}_subclones.txt"
            if (output_dir == 'output') {
                return "${output_dir}/${published_name}"
            }
            return "${output_dir}/${task.process.split(':')[-1]}/${published_name}"
        },
        failOnError: false

    ext log_dir_suffix: { "-${tumor_id}-${normal_id}" },
        containerOptions: { "${params.container_mount_flag} ${META.battenberg_reference}:/opt/battenberg_reference/" }

    input:
        val(META)
        val(battenberg_sex)
        tuple val(tumor_id), path(tumor_bam), path(tumor_bam_index), \
            val(normal_id), path(normal_bam), path(normal_bam_index)

    output:
        path "${output_filename}_subclones.txt", emit: subclones_cna
        path "${tumor_id}_refit_suggestion.txt", emit: default_refit_suggestion
        path "${tumor_id}*.txt"
        path "${tumor_id}*.png"
        path "${tumor_id}*.tab", emit: tumor_normal_baf_logr_files
        path "sample_g.txt"

    script:
    output_filename = generate_standard_filename(
        "Battenberg-${params.battenberg_version}",
        params.dataset_id,
        tumor_id,
        [:]
    )

    """
    set -euo pipefail

    cp /usr/local/lib/R/site-library/Battenberg/example/battenberg_wgs.R ./battenberg_wgs.R

    sed -i \
        -e "s|^IMPUTEINFOFILE <- .*|IMPUTEINFOFILE <- '/opt/battenberg_reference/impute_info.txt';|" \
        -e "s|^G1000PREFIX <- .*|G1000PREFIX <- '/opt/battenberg_reference/1000G_loci_hg38/1kg.phase3.v5a_GRCh38nounref_allele_index_chr';|" \
        -e "s|^G1000PREFIX[.]AC <- .*|G1000PREFIX.AC <- '/opt/battenberg_reference/1000G_loci_hg38/1kg.phase3.v5a_GRCh38nounref_loci_chr';|" \
        -e "s|^GCCORRECTPREFIX <- .*|GCCORRECTPREFIX <- '/opt/battenberg_reference/GC_correction_hg38/1000G_GC_chr';|" \
        -e "s|^REPLICCORRECTPREFIX <- .*|REPLICCORRECTPREFIX <- '/opt/battenberg_reference/RT_correction_hg38/1000G_RT_chr';|" \
        -e "s|^PROBLEMLOCI <- .*|PROBLEMLOCI <- '/opt/battenberg_reference/probloci/probloci.txt.gz';|" \
        ./battenberg_wgs.R

    Rscript ./battenberg_wgs.R \
        -t ${tumor_id} \
        -n ${normal_id} \
        --tb `readlink -f ${tumor_bam}` \
        --nb `readlink -f ${normal_bam}` \
        -o ./ \
        --sex ${battenberg_sex} \
        --cpu ${task.cpus} \
        --min_rho ${params.min_rho} \
        --max_rho ${params.max_rho} \
        --min_ploidy ${params.min_psi} \
        --max_ploidy ${params.max_psi} \
        --min_goodness_of_fit ${params.min_goodness_of_fit} \
        --balanced_threshold ${params.balanced_threshold} \
        --min_normal_depth ${params.min_normal_depth} \
        --min_base_qual ${params.min_base_qual} \
        --min_map_qual ${params.min_map_qual}

    mv ./${tumor_id}_subclones.txt ./${output_filename}_subclones.txt
    """
}
