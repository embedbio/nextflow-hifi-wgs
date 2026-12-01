nextflow.enable.types = true

include { glnexus_trio_by_chrom; concat_glnexus_vcf } from '../../modules/glnexus'

workflow GLNEXUS_TRIO {

    take:
    deeptrio_gvcf_ch: Channel<GlnexusTrioGvcf>  // per-sample gVCFs, with role 'child', 'parent1', or 'parent2'
    ch_chroms: Channel<String>                  // chromosome names (e.g. 'chr1', 'chr2', ...)
    region_bed: Path                            // full BED file

    main:
    // Regroup the per-sample gVCFs by family into a single child/parent1/parent2 record
    glnexus_prepared_ch = deeptrio_gvcf_ch
        .map { s -> tuple(s.family_id, s) }
        .groupBy()
        .map { family_id, members ->
            def child   = members.find { member -> member.role == 'child' }
            def parent1 = members.find { member -> member.role == 'parent1' }
            def parent2 = members.find { member -> member.role == 'parent2' }

            record(
                family_id: family_id,
                child_gvcf: child.gvcf,   child_tbi: child.gvcf_tbi,
                p1_gvcf: parent1.gvcf,    p1_tbi: parent1.gvcf_tbi,
                p2_gvcf: parent2.gvcf,    p2_tbi: parent2.gvcf_tbi
            )
        }

    // Scatter: combine each prepared trio with every chromosome
    scattered_ch = glnexus_prepared_ch
        .combine(ch_chroms)
        .map { trio, chrom -> trio + record(chrom: chrom) }

    // Run GLnexus per family per chromosome
    joint_by_chrom_ch = glnexus_trio_by_chrom(scattered_ch, region_bed)

    // Gather: group all per-chrom results by family_id, then concat
    concat_input_ch = joint_by_chrom_ch
        .map { r -> tuple(r.family_id, r) }
        .groupBy()
        .map { family_id, chroms ->
            record(
                family_id: family_id,
                vcfs: chroms.collect { r -> r.vcf }.toList(),
                tbis: chroms.collect { r -> r.vcf_tbi }.toList()
            )
        }

    joint_ch = concat_glnexus_vcf(concat_input_ch)

    emit:
    joint: Channel<GlnexusJointVcf> = joint_ch
}

record GlnexusTrioGvcf {
    family_id: String
    sample_id: String
    role: String
    gvcf: Path
    gvcf_tbi: Path
}

record GlnexusJointVcf {
    family_id: String
    vcf: Path
    vcf_tbi: Path
}
