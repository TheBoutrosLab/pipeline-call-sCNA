#!/usr/bin/env nextflow

/**
* Check compress_intermediates_Battenberg on three small fixtures: one gzip
* file per input, level-9 bytes without name or timestamp, and unchanged
* sources. Run through the wrapper, which also checks the published paths:
*
*     bash test/assert_battenberg_gzip.sh
*/

params.sample = 'T'
params.dataset_id = 'D'
params.battenberg_version = 'test'
params.docker_image_battenberg = 'battenberg:test'

include { compress_intermediates_Battenberg } from '../module/compress_intermediates_Battenberg'

workflow {
    def fixtures = [
        'T_mutantBAF.tab': 'Chromosome\tPosition\tT\n1\t100\t0.25\n',
        'T.BAFsegmented.txt': 'Chromosome\tPosition\tBAF\tBAFseg\n1\t100\t0.25\t0.5\n',
        'sample_g.txt': 'ID_1 ID_2 missing sex\n0 0 0 D\n'
    ]

    def fixture_dir = file("${workflow.workDir}/assert_battenberg_gzip_fixtures")
    fixture_dir.mkdirs()
    def tables = fixtures.collect { name, content ->
        def table = fixture_dir.resolve(name)
        table.text = content
        return table
    }

    compress_intermediates_Battenberg(
        [workflow_output_dir: params.output_root],
        params.sample,
        tables
    )

    compress_intermediates_Battenberg.out
        .map { compressed ->
            def failures = []

            def expected_names = fixtures.keySet().collect { name -> "${name}.gz".toString() }.sort()
            def actual_names = compressed.collect { gz -> gz.name }.sort()
            if (actual_names != expected_names) {
                failures << "expected task files ${expected_names}, found ${actual_names}"
            }

            compressed.each { gz ->
                def source = fixture_dir.resolve(gz.name - '.gz')
                def content = fixtures[source.name].bytes

                def reference = new ProcessBuilder('gzip', '-9', '-n', '-c')
                    .redirectInput(source.toFile())
                    .start()
                    .inputStream
                    .bytes
                if (gz.bytes != reference) {
                    failures << "${gz.name} differs from gzip -9 -n -c"
                }

                def decompressed = gz.withInputStream { stream ->
                    new java.util.zip.GZIPInputStream(stream).bytes
                }
                if (decompressed != content) {
                    failures << "${gz.name} does not decompress to the fixture contents"
                }

                if (source.bytes != content) {
                    failures << "${source.name} was modified"
                }
            }

            if (failures) {
                error("compress_intermediates_Battenberg failures:\n" + failures.join('\n'))
            }

            return "compress_intermediates_Battenberg wrote ${compressed.size()} matching gzip files"
        }
        .view()
}
