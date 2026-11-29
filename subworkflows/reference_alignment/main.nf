nextflow.enable.types = true

include { pbmm2_align; PBMM2_ALIGN_SPOT_CHUNK;  MERGE_SPOT_CHUNKS; MAKE_PBI} from '../../modules/pbtools'

workflow PBMM2_ALIGN {
    take:
    ref_file: Path                       // Path to reference genome file
    alignment_ch: Channel<UnalignedBam>

    main:
    aligned_ch = pbmm2_align(ref_file, alignment_ch)

    emit:
    aligned: Channel<AlignedBam> = aligned_ch
}

workflow PBMM2_SPOT_WGS {

    take:
    ref_mmi: Path                            // path(ref.mmi)
    unaligned_bam_ch: Channel<UnalignedBam>

    main:
    // 1. Check whether a .pbi exists alongside each BAM file
    //    (resolveSibling keeps the s3:// scheme, which "${bam}.pbi" would drop)
    has_pbi_ch   = unaligned_bam_ch.filter { s -> pbi_path(s.unaligned_bam).exists() }
    needs_pbi_ch = unaligned_bam_ch.filter { s -> !pbi_path(s.unaligned_bam).exists() }

    // 2. Generate .pbi for BAMs that lack one
    made_pbi_ch = MAKE_PBI(needs_pbi_ch)

    // 3. Attach existing .pbi files for BAMs that already have one
    existing_pbi_ch = has_pbi_ch
        .map { s -> s + record(pbi: pbi_path(s.unaligned_bam)) }

    // 4. Combine both branches back into one channel of (sample_id, unaligned_bam, pbi)
    ready_for_scatter_ch = made_pbi_ch.mix(existing_pbi_ch)

    // 5. Scale chunk count dynamically (1 chunk per 4-5 GB of input BAM, Min 12, Max 24)
    scatter_ch = ready_for_scatter_ch
        .flatMap { s ->
            def bam_gb = s.unaligned_bam.size() / (1024 * 1024 * 1024)
            def num_chunks = Math.max(12, Math.min(24, (bam_gb / 4.5).intValue()))

            (1..num_chunks).collect { chunk_id ->
                s + record(chunk_id: chunk_id, total_chunks: num_chunks)
            }
        }

    // 6. Align scattered chunks in parallel on AWS Batch Spot nodes
    chunk_bams_ch = PBMM2_ALIGN_SPOT_CHUNK(ref_mmi, scatter_ch)

    // 7. Group output chunks per sample ID
    grouped_chunks_ch = chunk_bams_ch
        .map { c -> tuple(c.sample_id, c.chunk_bam) }
        .groupBy()
        .map { sample_id, chunk_bams -> record(sample_id: sample_id, chunk_bams: chunk_bams) }

    // 8. Merge into final genome BAM & index
    aligned_ch = MERGE_SPOT_CHUNKS(grouped_chunks_ch)

    emit:
    aligned: Channel<AlignedBam> = aligned_ch
}

// The PacBio index that sits next to an unaligned BAM
def pbi_path(bam: Path) -> Path {
    return bam.resolveSibling("${bam.name}.pbi")
}

record UnalignedBam {
    sample_id: String
    unaligned_bam: Path
}

record AlignedBam {
    sample_id: String
    bam: Path
    bai: Path
}
