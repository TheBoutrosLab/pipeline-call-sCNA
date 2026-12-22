include { prepare_gSNP_BCFtools; prepare_sSV_BCFtools; merge_sCNA_BCFtools; convert_sCNA_BCFtools } from "./delly_bcftools"
include { call_sCNA_Delly; genotype_sCNA_Delly; filter_sCNA_Delly } from "./delly"
include { generate_checksum_PipeVal as generate_sha512_Delly } from "../external/pipeline-Nextflow-module/modules/PipeVal/generate-checksum/main.nf"

workflow workflow_delly {
    take:
    META
    paired_input_channel

    main:
    // The single pair as a value, so that the normal, merge and later steps can reuse it
    // together with the tumour output
    pair = paired_input_channel.first()

    pair_ids = pair.map{
        tumor_id, tumor_bam, tumor_bam_index, normal_id, normal_bam, normal_bam_index ->
            [tumor_id, normal_id]
    }

    String delly_sex = [
        'XY': 'male',
        'XX': 'female'
    ][params.genetic_sex]

    reference_fasta = [file(params.reference_fasta), file("${params.reference_fasta}.fai")]
    cnv_exclude_map = file(params.delly_cnv_exclude_map)

    // Each evidence channel supplies exactly one value: an indexed BCF with its CSI,
    // or an empty list when no file is used. An empty channel would emit nothing
    // and suppress the whole pair.
    //
    // SNPs come from the germline calls when they leave usable sites, otherwise from
    // the common SNP sites when given, otherwise DELLY runs without SNPs.
    common_snp_sites = params.containsKey('delly_common_snp_sites')
        ? [file(params.delly_common_snp_sites), file("${params.delly_common_snp_sites}.csi", checkIfExists: true)]
        : []

    if (params.input.containsKey('germline_snp_calls')) {
        prepare_gSNP_BCFtools(
            META,
            pair_ids,
            [file(params.input.germline_snp_calls), file(params.germline_snp_calls_index)]
        )
        snp_evidence = prepare_gSNP_BCFtools.out.sites
            .map{ sites, sites_index, retained ->
                if (retained.toInteger() > 0) {
                    return [sites, sites_index]
                }
                def fallback = common_snp_sites
                    ? 'Using delly_common_snp_sites instead.'
                    : 'DELLY will run without SNPs, assuming purity 1 and ploidy 2.'
                log.warn "input.germline_snp_calls has no PASS biallelic SNPs heterozygous in the matched normal. ${fallback}"
                return common_snp_sites
            }
    } else {
        snp_evidence = Channel.value(common_snp_sites)
    }

    if (params.input.containsKey('delly_sv_calls')) {
        prepare_sSV_BCFtools(
            META,
            pair_ids,
            [file(params.input.delly_sv_calls), file(params.delly_sv_calls_index)]
        )
        sv_evidence = prepare_sSV_BCFtools.out.sv
    } else {
        sv_evidence = Channel.value([])
    }

    call_sCNA_Delly(
        META,
        pair.map{
            tumor_id, tumor_bam, tumor_bam_index, normal_id, normal_bam, normal_bam_index ->
                [tumor_id, tumor_bam, tumor_bam_index, normal_id]
        },
        reference_fasta,
        cnv_exclude_map,
        delly_sex,
        snp_evidence,
        sv_evidence
    )

    // A fitted ploidy below 1.5 calls the tumor's typical coverage a single copy, which halves
    // every copy number. The warning leaves the calls unchanged.
    call_sCNA_Delly.out.fit_ploidy
        .subscribe{ tumor_id, fit_ploidy ->
            if (fit_ploidy && fit_ploidy.toFloat() < 1.5) {
                log.warn "DELLY fitted ploidy ${fit_ploidy} for ${tumor_id}, calling the tumor's typical coverage a single copy. This can halve every copy number, report unchanged regions as somatic losses and drop real gains. Review the fit and consider setting delly_tumor_ploidy, usually to 2, and delly_tumor_purity."
            }
        }

    genotype_sCNA_Delly(
        META,
        pair.map{
            tumor_id, tumor_bam, tumor_bam_index, normal_id, normal_bam, normal_bam_index ->
                [tumor_id, normal_id, normal_bam, normal_bam_index]
        },
        reference_fasta,
        cnv_exclude_map,
        delly_sex,
        call_sCNA_Delly.out.tumor_cnv,
        snp_evidence
    )

    merge_sCNA_BCFtools(
        META,
        pair_ids,
        call_sCNA_Delly.out.tumor_cnv,
        genotype_sCNA_Delly.out.control_cnv
    )

    filter_sCNA_Delly(
        META,
        pair_ids,
        merge_sCNA_BCFtools.out.paired_cnv,
        merge_sCNA_BCFtools.out.sample_sheet
    )

    convert_sCNA_BCFtools(
        META,
        pair_ids,
        filter_sCNA_Delly.out.somatic_cnv
    )

    checksum_meta = META.map{ base_m ->
        base_m + [
            'output_dir': "${base_m.workflow_output_dir}/output",
            'docker_image': params.docker_image_validate
        ]
    }

    generate_sha512_Delly(
        checksum_meta.combine(
            filter_sCNA_Delly.out.somatic_cnv
                .mix(convert_sCNA_BCFtools.out.somatic_cnv_vcf)
                .flatten()
        )
    )

    emit:
    somatic_cnv = filter_sCNA_Delly.out.somatic_cnv
    somatic_cnv_vcf = convert_sCNA_BCFtools.out.somatic_cnv_vcf
}
