nextflow.enable.types = true

include { concat_wgs_vcf } from '../../modules/deepvariant'

workflow CONCAT_AND_SPLIT_WGS {

    take:
    ch_chrom_chunks: Channel<ChromMergedVcf>  // per-chromosome VCFs / gVCFs
    sample_roles_ch: Channel<SampleRole>

    main:
    // Regroup all chromosomes together per (family_id, sample_id, file_type)
    wgs_input_ch = ch_chrom_chunks
        .map { r -> tuple(record(family_id: r.family_id, sample_id: r.sample_id, file_type: r.file_type), r) }
        .groupBy()
        .map { key, chroms ->
            key + record(
                chrom_files: chroms.collect { r -> r.vcf }.toList(),
                tbis: chroms.collect { r -> r.vcf_tbi }.toList()
            )
        }

    merged_ch = concat_wgs_vcf(wgs_input_ch)

    // Split merged output by file type
    vcf_merged_ch = merged_ch.filter { m -> m.file_type == 'vcf.gz' }

    // Join gVCFs with sample roles on sample_id
    glnexus_input_ch = merged_ch
        .filter { m -> m.file_type == 'g.vcf.gz' }
        .map { m -> record(family_id: m.family_id, sample_id: m.sample_id, gvcf: m.vcf, gvcf_tbi: m.vcf_tbi) }
        .join(sample_roles_ch, by: 'sample_id')

    emit:
    vcf_merged: Channel<GenomeMergedVcf> = vcf_merged_ch
    glnexus_input: Channel<GlnexusInput> = glnexus_input_ch
}

record ChromMergedVcf {
    family_id: String
    sample_id: String
    file_type: String
    vcf: Path
    vcf_tbi: Path
}

record SampleRole {
    sample_id: String
    role: String
}

record GenomeMergedVcf {
    family_id: String
    sample_id: String
    vcf: Path
    vcf_tbi: Path
}

record GlnexusInput {
    family_id: String
    sample_id: String
    role: String
    gvcf: Path
    gvcf_tbi: Path
}
