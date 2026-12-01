nextflow.enable.types = true

include { deeptrio_wgs_by_chrom; concat_chrom_chunks_vcf } from '../../modules/deepvariant'
include { concat_wgs_vcf as concat_genome_vcf; concat_wgs_vcf as concat_genome_gvcf } from '../../modules/deepvariant'
include { slice_trio_bams_by_interval } from '../../modules/samtools'


workflow DEEPTRIO_WGS {

    take:
    ref_file: Path
    ref_index_file: Path
    trio_bam_ch: Channel<DeeptrioTrio>
    bed_chunks_ch: Channel<Path>       // e.g. channel.fromPath("beds/*.bed")

    main:
    // 1. Combine trio BAMs with each 50MB BED chunk
    scatter_ch = trio_bam_ch
        .combine(bed_chunks_ch)
        .map { trio, bed -> trio + record(interval_bed: bed) }

    // 2. Extract 50MB regional mini-BAMs for child/parent1/parent2 using samtools
    sliced_ch = slice_trio_bams_by_interval(scatter_ch)

    // 3. Call DeepTrio across 50MB chunks in parallel
    chunk_calls_ch = deeptrio_wgs_by_chrom(
        ref_file,
        ref_index_file,
        sliced_ch
    )

    // 4. Fan the per-member VCF/gVCF outputs out into one item per file, keyed by
    //    (family_id, sample_id, chrom, file_type), and group the chunks of each key
    chunks_ch = chunk_calls_ch
        .flatMap { c ->
            def chrom = c.interval.tokenize('_')[0]   // e.g. "chr1_0_50000000" -> "chr1"
            [
                tuple(record(family_id: c.family_id, sample_id: c.child_id, chrom: chrom, file_type: 'vcf.gz'),   record(vcf: c.child_vcf,  tbi: c.child_vcf_tbi)),
                tuple(record(family_id: c.family_id, sample_id: c.child_id, chrom: chrom, file_type: 'g.vcf.gz'), record(vcf: c.child_gvcf, tbi: c.child_gvcf_tbi)),
                tuple(record(family_id: c.family_id, sample_id: c.p1_id,    chrom: chrom, file_type: 'vcf.gz'),   record(vcf: c.p1_vcf,     tbi: c.p1_vcf_tbi)),
                tuple(record(family_id: c.family_id, sample_id: c.p1_id,    chrom: chrom, file_type: 'g.vcf.gz'), record(vcf: c.p1_gvcf,    tbi: c.p1_gvcf_tbi)),
                tuple(record(family_id: c.family_id, sample_id: c.p2_id,    chrom: chrom, file_type: 'vcf.gz'),   record(vcf: c.p2_vcf,     tbi: c.p2_vcf_tbi)),
                tuple(record(family_id: c.family_id, sample_id: c.p2_id,    chrom: chrom, file_type: 'g.vcf.gz'), record(vcf: c.p2_gvcf,    tbi: c.p2_gvcf_tbi))
            ]
        }
        .groupBy()
        .map { key, chunks ->
            key + record(
                chunk_files: chunks.collect { f -> f.vcf }.toList(),
                chunk_indices: chunks.collect { f -> f.tbi }.toList()
            )
        }

    // 5. Merge 50MB chunks into single per-chromosome VCFs and gVCFs
    chrom_merged_ch = concat_chrom_chunks_vcf(chunks_ch)

    // 6. Group per-chromosome files by (family_id, sample_id, file_type) for genome-wide merging
    genome_inputs_ch = chrom_merged_ch
        .map { r -> tuple(record(family_id: r.family_id, sample_id: r.sample_id, file_type: r.file_type), r) }
        .groupBy()
        .map { key, chroms ->
            key + record(
                chrom_files: chroms.collect { r -> r.vcf }.toList(),
                tbis: chroms.collect { r -> r.vcf_tbi }.toList()
            )
        }

    // 7. Concatenate per-chromosome files into final genome-wide VCF/gVCF per trio member
    vcf_out_ch  = concat_genome_vcf(genome_inputs_ch.filter { g -> g.file_type == 'vcf.gz' })
    gvcf_out_ch = concat_genome_gvcf(genome_inputs_ch.filter { g -> g.file_type == 'g.vcf.gz' })

    // 8. Join each trio member's VCF and gVCF into one record
    samples_ch = vcf_out_ch
        .map { v -> record(family_id: v.family_id, sample_id: v.sample_id, vcf: v.vcf, vcf_tbi: v.vcf_tbi) }
        .join(
            gvcf_out_ch.map { g -> record(sample_id: g.sample_id, gvcf: g.vcf, gvcf_tbi: g.vcf_tbi) },
            by: 'sample_id'
        )

    emit:
    samples: Channel<DeeptrioSample> = samples_ch
}

record DeeptrioTrio {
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

record DeeptrioSample {
    family_id: String
    sample_id: String
    vcf: Path
    vcf_tbi: Path
    gvcf: Path
    gvcf_tbi: Path
}
