#!/usr/bin/env nextflow

/**
* Check battenberg_output_dir() and is_battenberg_gzip_input() against
* battenberg_output_inventory.tsv for both retention settings, and
* battenberg_published_name() against the gzip design examples. Run from the
* repository root:
*
*     nextflow run test/assert_battenberg_output_dir.nf
*/

include { battenberg_output_dir; battenberg_published_name; is_battenberg_gzip_input } from '../module/battenberg_output_dir'

workflow {
    def rows = file("${projectDir}/battenberg_output_inventory.tsv")
        .readLines()
        .drop(1)
        .collect { line -> line.split('\t') }

    if (rows.size() == 0) {
        error('battenberg_output_inventory.tsv has no data rows')
    }

    def mismatches = []
    def gzip_mismatches = []
    def gzip_counts = [(true): 0, (false): 0]
    rows.each { row ->
        def basename = row[0]
        def expected_dir = row[1]
        [true, false].each { save_intermediates ->
            def expected = (!save_intermediates && expected_dir == 'intermediate') ? null : expected_dir
            def actual = battenberg_output_dir(basename, save_intermediates)
            if (actual != expected) {
                mismatches << "basename=${basename} flag=${save_intermediates} expected=${expected} actual=${actual}"
            }

            def expected_gzip = save_intermediates && expected_dir == 'intermediate' &&
                (basename.endsWith('.txt') || basename.endsWith('.tab'))
            def actual_gzip = is_battenberg_gzip_input(basename, actual)
            if (actual_gzip != expected_gzip) {
                gzip_mismatches << "basename=${basename} flag=${save_intermediates} expected=${expected_gzip} actual=${actual_gzip}"
            }
            if (actual_gzip) {
                gzip_counts[save_intermediates] += 1
            }
        }
    }

    if (mismatches) {
        error("battenberg_output_dir mismatches:\n" + mismatches.join('\n'))
    }

    if (gzip_mismatches) {
        error("is_battenberg_gzip_input mismatches:\n" + gzip_mismatches.join('\n'))
    }

    def prefix = 'Battenberg-test_D_T'
    def name_mismatches = [
        'T_mutantLogR_gcCorrected.tab': "${prefix}_mutantLogR-gcCorrected.tab",
        'T.BAFsegmented.txt': "${prefix}_T.BAFsegmented.txt",
        'sample_g.txt': "${prefix}_sample-g.txt",
        'T_subclones_1.txt': "${prefix}_subclones-1.txt",
        (prefix + '_subclones.txt'): "${prefix}_subclones.txt",
        'T_rho_and_psi.txt': "${prefix}_rho-and-psi.txt"
    ].collect { basename, expected ->
        def actual = battenberg_published_name(basename, 'T', prefix)
        actual == expected.toString() ? null : "basename=${basename} expected=${expected} actual=${actual}"
    }.findAll()

    if (name_mismatches) {
        error("battenberg_published_name mismatches:\n" + name_mismatches.join('\n'))
    }

    log.info("battenberg_output_dir matches all ${rows.size()} inventory rows for both retention settings")
    log.info("is_battenberg_gzip_input selects ${gzip_counts[true]} rows with retention on and ${gzip_counts[false]} with retention off")
    log.info("battenberg_published_name matches all design examples")
}
