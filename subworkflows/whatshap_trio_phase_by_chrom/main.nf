// subworkflows/local/whatshap_trio_phase_by_chrom/main.nf
nextflow.enable.types = true

include { WHATSHAP_PHASE_CHROM }    from '../../modules/whatshap'
include { CONCAT_PHASED_VCFS }      from '../../modules/whatshap'
include { WHATSHAP_STATS_HAPLOTAG } from '../../modules/whatshap'

workflow WHATSHAP_TRIO_PHASE_BY_CHROM {
    take:
    glnexus_vcf_ch: Channel<WhatshapJointVcf>  // e.g. GLNEXUS_TRIO output
    trio_bam_ch: Channel<WhatshapTrio>         // e.g. the assembled trio records
    ch_reference: Path                         // reference fasta
    ch_ref_index: Path                         // reference fasta index
    chromosomes: Channel<String>               // channel.fromList(params.chromosomes)

    main:
    // Attach each family's joint-called VCF to its trio BAMs
    trio_input_ch = glnexus_vcf_ch.join(trio_bam_ch, by: 'family_id')

    // Scatter: combine each trio with every chromosome
    phase_input_ch = trio_input_ch
        .combine(chromosomes)
        .map { trio, chrom -> trio + record(chrom: chrom) }

    // Phase each chromosome independently
    phased_by_chrom_ch = WHATSHAP_PHASE_CHROM(phase_input_ch, ch_reference, ch_ref_index)

    // Gather: group per-chrom results by family_id, then concatenate
    to_merge_ch = phased_by_chrom_ch
        .map { r -> tuple(r.family_id, r) }
        .groupBy()
        .map { family_id, chroms ->
            record(
                family_id: family_id,
                phased_vcfs: chroms.collect { r -> r.phased_vcf }.toList(),
                phased_vcfs_tbi: chroms.collect { r -> r.phased_vcf_tbi }.toList()
            )
        }

    merged_ch = CONCAT_PHASED_VCFS(to_merge_ch)

    // Post-phase: stats + haplotag on the merged VCF
    stats_input_ch = merged_ch
        .map { m -> record(family_id: m.family_id, vcf: m.phased_vcf, vcf_tbi: m.phased_vcf_tbi) }
        .join(trio_bam_ch, by: 'family_id')

    haplotag_ch = WHATSHAP_STATS_HAPLOTAG(stats_input_ch, ch_reference, ch_ref_index)

    // The two outputs are kept separate (instead of joined) so that downstream
    // annotation of the phased VCF does not wait for haplotagging.
    emit:
    phased_vcf: Channel<WhatshapPhasedVcf> = merged_ch
    haplotagged: Channel<WhatshapHaplotagged> = haplotag_ch
}

record WhatshapJointVcf {
    family_id: String
    vcf: Path
    vcf_tbi: Path
}

record WhatshapTrio {
    family_id: String
    child_id: String
    child_bam: Path
    child_bai: Path
    p1_id: String
    p1_bam: Path
    p1_bai: Path
    p2_id: String
    p2_bam: Path
    p2_bai: Path
}

record WhatshapPhasedVcf {
    family_id: String
    phased_vcf: Path
    phased_vcf_tbi: Path
}

record WhatshapHaplotagged {
    family_id: String
    child_id: String
    haplotagged_bam: Path
    ped_file: Path
    block_stats: Path
    block_gtf: Path
}
