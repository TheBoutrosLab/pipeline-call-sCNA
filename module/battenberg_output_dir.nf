include { sanitize_string } from '../external/pipeline-Nextflow-module/modules/common/generate_standardized_filename/main.nf'

/**
* Choose the published subdirectory for a Battenberg caller file.
*
* @param basename Task filename before the published name is formatted.
* @param save_intermediates Whether to publish files outside the key results and QC.
* @return `output`, `QC` or `intermediate`, or `null` to skip publication.
*/
def battenberg_output_dir(String basename, boolean save_intermediates) {
    if (basename ==~ /.*_(subclones|rho_and_psi|cellularity_ploidy|refit_suggestion)\.txt/ ||
        basename ==~ /.*_(BattenbergProfile.*|subclones_chr.*|distance)\.png/) {
        return 'output'
    }

    if (basename ==~ /.*(\.tumour|\.germline|_coverage|_alleleratio|_totalcn_chrom_plot)\.png/) {
        return 'QC'
    }

    return save_intermediates ? 'intermediate' : null
}

/**
* Decide whether a Battenberg caller file is published as a gzip file.
*
* @param basename Task filename before the published name is formatted.
* @param directory Result of `battenberg_output_dir` for the same basename.
* @return `true` for an intermediate `.txt` or `.tab` file.
*/
def is_battenberg_gzip_input(String basename, String directory) {
    return directory == 'intermediate' && (basename.endsWith('.txt') || basename.endsWith('.tab'))
}

/**
* Format the published name of a Battenberg caller file.
*
* @param basename Task filename before the published name is formatted.
* @param tumor_id Tumour sample ID that prefixes most task filenames.
* @param output_filename Standardized filename prefix for the tumour sample.
* @return Published filename without a directory.
*/
def battenberg_published_name(String basename, String tumor_id, String output_filename) {
    if (basename.endsWith("${output_filename}_subclones.txt")) {
        return "${output_filename}_subclones.txt"
    }

    return "${output_filename}_${sanitize_string(basename.replace("${tumor_id}_", ''))}"
}
