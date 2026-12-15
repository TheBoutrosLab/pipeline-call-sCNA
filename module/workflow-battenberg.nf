include { call_SubclonalCopyNumber_Battenberg } from "./call_SubclonalCopyNumber_Battenberg"
include { compress_intermediates_Battenberg } from "./compress_intermediates_Battenberg"
include { battenberg_output_dir; is_battenberg_gzip_input } from "./battenberg_output_dir"
include { suggest_refit_Battenberg } from "./suggest_refit_Battenberg"
include { workflow_plot_BAFLogR } from "./workflow-plot-BPG"
include { prepare_CNASignaturesInput_Battenberg } from "./prepare_CNASignaturesInput_Battenberg"
include { extract_CNASignatures_SigProfilerExtractor } from "./extract_CNASignatures_SigProfilerExtractor"
include { generate_checksum_PipeVal as generate_sha512_Battenberg } from "../external/pipeline-Nextflow-module/modules/PipeVal/generate-checksum/main.nf"

workflow workflow_battenberg {
    take:
    META
    paired_input_channel

    main:
    String battenberg_sex = [
        'XY': 'male',
        'XX': 'female'
    ][params.genetic_sex]

    call_SubclonalCopyNumber_Battenberg(
        META,
        battenberg_sex,
        paired_input_channel
    )

    if (params.save_battenberg_intermediate_files) {
        // A tumour ID of `sample` makes `sample*.txt` match sample_g.txt too,
        // so take that file from its own channel only.
        call_SubclonalCopyNumber_Battenberg.out.tumor_text_files
            .flatten()
            .filter { table -> table.name != 'sample_g.txt' }
            .mix(
                call_SubclonalCopyNumber_Battenberg.out.sample_g,
                call_SubclonalCopyNumber_Battenberg.out.tumor_normal_baf_logr_files.flatten()
            )
            .filter { table -> is_battenberg_gzip_input(table.name, battenberg_output_dir(table.name, true)) }
            .toSortedList()
            .set { battenberg_gzip_inputs }

        compress_intermediates_Battenberg(
            META,
            params.sample,
            battenberg_gzip_inputs
        )
    }

    input_ch_script = Channel.fromPath("${projectDir}/script", checkIfExists: true)
    input_ch_reference_dict = Channel.fromPath(params.reference_dict, checkIfExists: true)

    suggest_refit_Battenberg(
        META,
        call_SubclonalCopyNumber_Battenberg.out.subclones_cna,
        call_SubclonalCopyNumber_Battenberg.out.default_refit_suggestion,
        params.sample,
        params.min_rho,
        params.min_psi,
        params.max_psi,
        input_ch_script
    )

    workflow_plot_BAFLogR(
        META,
        paired_input_channel,
        call_SubclonalCopyNumber_Battenberg.out.tumor_normal_baf_logr_files,
        input_ch_script,
        input_ch_reference_dict
    )

    prepare_CNASignaturesInput_Battenberg(
        META,
        params.sample,
        call_SubclonalCopyNumber_Battenberg.out.subclones_cna,
        input_ch_script
    )

    extract_CNASignatures_SigProfilerExtractor(
        META,
        params.sample,
        "BATTENBERG",
        prepare_CNASignaturesInput_Battenberg.out.battenberg_signature_input,
        input_ch_script
    )

    checksum_meta = META.map{ base_m ->
        base_m + [
            'output_dir': "${base_m.workflow_output_dir}/output",
            'docker_image': params.docker_image_validate
        ]
    }

    generate_sha512_Battenberg(
        checksum_meta.combine(call_SubclonalCopyNumber_Battenberg.out.subclones_cna)
    )

    emit:
    subclones_cna = call_SubclonalCopyNumber_Battenberg.out.subclones_cna
    default_refit_suggestion = call_SubclonalCopyNumber_Battenberg.out.default_refit_suggestion
    tumor_normal_baf_logr_files = call_SubclonalCopyNumber_Battenberg.out.tumor_normal_baf_logr_files
    custom_refit_suggestion = suggest_refit_Battenberg.out.custom_refit_suggestion
}
