#!/usr/bin/env nextflow

log.info """\
-------------------------------------------------------------------------
        C O M P R E S S  I N T E R M E D I A T E S - B A T T E N B E R G
-------------------------------------------------------------------------
Docker Images:
- docker_image_battenberg: ${params.docker_image_battenberg}
"""

include { generate_standard_filename } from '../external/pipeline-Nextflow-module/modules/common/generate_standardized_filename/main.nf'
include { battenberg_published_name } from './battenberg_output_dir'

/**
* Compress retained Battenberg intermediate text files with gzip level 9.
*/
process compress_intermediates_Battenberg {
    container params.docker_image_battenberg

    tag "${tumor_id}"

    publishDir "${META.workflow_output_dir}/intermediate/${task.process.split(':')[-1]}",
        pattern: "*.{txt,tab}.gz",
        mode: "copy",
        saveAs: {
            def basename = file(it).getName().replaceFirst(/\.gz$/, '')
            return "${battenberg_published_name(basename, tumor_id, output_filename)}.gz"
        },
        failOnError: false

    ext log_dir_suffix: { "-${tumor_id}" }

    input:
        val(META)
        val(tumor_id)
        path(tables, stageAs: 'tables/*')

    output:
        path "*.{txt,tab}.gz"

    script:
    output_filename = generate_standard_filename(
        "Battenberg-${params.battenberg_version}",
        params.dataset_id,
        tumor_id,
        [:]
    )

    '''
    set -euo pipefail

    for table in tables/*; do
        gzip -9 -n -c < "$table" > "${table##*/}.gz"
    done
    '''
}
