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
