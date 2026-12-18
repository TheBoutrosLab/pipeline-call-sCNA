include { prepare_gSNP_BCFtools; prepare_sSV_BCFtools } from "./delly_bcftools"

workflow workflow_delly {
    take:
    META
    paired_input_channel

    main:
    pair_ids = paired_input_channel.map{
        tumor_id, tumor_bam, tumor_bam_index, normal_id, normal_bam, normal_bam_index ->
            [tumor_id, normal_id]
    }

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
            .first()
    } else {
        snp_evidence = Channel.value(common_snp_sites)
    }

    if (params.input.containsKey('delly_sv_calls')) {
        prepare_sSV_BCFtools(
            META,
            pair_ids,
            [file(params.input.delly_sv_calls), file(params.delly_sv_calls_index)]
        )
        sv_evidence = prepare_sSV_BCFtools.out.sv.first()
    } else {
        sv_evidence = Channel.value([])
    }
}
