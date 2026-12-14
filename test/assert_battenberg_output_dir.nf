#!/usr/bin/env nextflow

/**
* Check battenberg_output_dir() against battenberg_output_inventory.tsv for
* both retention settings. Run from the repository root:
*
*     nextflow run test/assert_battenberg_output_dir.nf
*/

include { battenberg_output_dir } from '../module/battenberg_output_dir'

workflow {
    def rows = file("${projectDir}/battenberg_output_inventory.tsv")
        .readLines()
        .drop(1)
        .collect { line -> line.split('\t') }

    if (rows.size() == 0) {
        error('battenberg_output_inventory.tsv has no data rows')
    }

    def mismatches = []
    rows.each { row ->
        def basename = row[0]
        def expected_dir = row[1]
        [true, false].each { save_intermediates ->
            def expected = (!save_intermediates && expected_dir == 'intermediate') ? null : expected_dir
            def actual = battenberg_output_dir(basename, save_intermediates)
            if (actual != expected) {
                mismatches << "basename=${basename} flag=${save_intermediates} expected=${expected} actual=${actual}"
            }
        }
    }

    if (mismatches) {
        error("battenberg_output_dir mismatches:\n" + mismatches.join('\n'))
    }

    log.info("battenberg_output_dir matches all ${rows.size()} inventory rows for both retention settings")
}
