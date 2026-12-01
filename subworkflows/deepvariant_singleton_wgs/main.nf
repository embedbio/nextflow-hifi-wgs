nextflow.enable.types = true

include { DEEPVARIANT_CHUNK; concat_full_genome_vcf_singleton; concat_chrom_chunks_vcf_singleton; deepvariant_wgs_parabricks} from '../../modules/deepvariant'
include {slice_singleton_bam_by_interval} from '../../modules/samtools'


workflow DEEPVARIANT_SINGLETON_WGS_PARABRICKS {

    take:
    ref_file: Path
    ref_index_file: Path
    aligned_bam_ch: Channel<DeepvariantSample>

    main:


    // Call variants genome-wide using Parabricks DeepVariant
    variants_ch = deepvariant_wgs_parabricks(
        ref_file,
        ref_index_file,
        aligned_bam_ch
    )

    emit:
    variants: Channel<DeepvariantVariants> = variants_ch
}

workflow DEEPVARIANT_SINGLETON_WGS {

    take:
    ref_file: Path
    ref_index_file: Path
    aligned_bam_ch: Channel<DeepvariantSample>
    bed_chunks_ch: Channel<Path>                // e.g. channel.fromPath("beds/*.bed")

    main:
    // 1. Combine sample BAM with each 50MB BED chunk
    scatter_ch = aligned_bam_ch
        .combine(bed_chunks_ch)
        .map { s, bed -> s + record(interval_bed: bed) }

    // 2. Extract 50MB regional mini-BAMs using samtools
    sliced_ch = slice_singleton_bam_by_interval(scatter_ch)

    // 3. Call variants across 50MB chunks in parallel
    chunk_calls_ch = DEEPVARIANT_CHUNK(
        ref_file,
        ref_index_file,
        sliced_ch
    )

    // 4. Fan each chunk out into its VCF and gVCF, keyed by (sample_id, chrom, file_type),
    //    and group the chunks of each key
    chrom_chunks_ch = chunk_calls_ch
        .flatMap { c ->
            def chrom = c.interval.tokenize('_')[0]   // e.g. "chr1_0_50000000" -> "chr1"
            [
                tuple(record(sample_id: c.sample_id, chrom: chrom, file_type: 'vcf.gz'),   record(vcf: c.vcf,  tbi: c.vcf_tbi)),
                tuple(record(sample_id: c.sample_id, chrom: chrom, file_type: 'g.vcf.gz'), record(vcf: c.gvcf, tbi: c.gvcf_tbi))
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
    chrom_merged_ch = concat_chrom_chunks_vcf_singleton(chrom_chunks_ch)

    // 6. Group per-chromosome files by (sample_id, file_type) for genome-wide merging
    genome_inputs_ch = chrom_merged_ch
        .map { r -> tuple(record(sample_id: r.sample_id, file_type: r.file_type), r) }
        .groupBy()
        .map { key, chroms ->
            key + record(
                chrom_vcfs: chroms.collect { r -> r.vcf }.toList(),
                chrom_tbis: chroms.collect { r -> r.vcf_tbi }.toList()
            )
        }

    // 7. Concatenate per-chromosome files into a genome-wide VCF and gVCF per sample
    genome_ch = concat_full_genome_vcf_singleton(genome_inputs_ch)

    // 8. Join each sample's VCF and gVCF into one record
    variants_ch = genome_ch
        .filter { g -> g.file_type == 'vcf.gz' }
        .map { g -> record(sample_id: g.sample_id, vcf: g.vcf, vcf_tbi: g.vcf_tbi) }
        .join(
            genome_ch
                .filter { g -> g.file_type == 'g.vcf.gz' }
                .map { g -> record(sample_id: g.sample_id, gvcf: g.vcf, gvcf_tbi: g.vcf_tbi) },
            by: 'sample_id'
        )

    emit:
    variants: Channel<DeepvariantVariants> = variants_ch
}

record DeepvariantSample {
    sample_id: String
    bam: Path
    bai: Path
}

record DeepvariantVariants {
    sample_id: String
    vcf: Path
    vcf_tbi: Path
    gvcf: Path
    gvcf_tbi: Path
}
