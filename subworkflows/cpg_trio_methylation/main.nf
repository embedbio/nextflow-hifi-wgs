nextflow.enable.types = true

include { cpg_methylation_calling } from '../../modules/pbtools'
include { samtools_index }          from '../../modules/samtools'

// Runs CpG methylation calling (pb-CpG-tools) on every haplotagged BAM in a
// trio: the child's haplotagged BAM (from WHATSHAP_TRIO_PHASE_BY_CHROM) and
// each parent's haplotagged BAM (from HIPHASE_TRIO_PARENTS).
workflow CPG_TRIO_METHYLATION {

    take:
    child_haplotagged_bam_ch: Channel<CpgChildBam>    // WHATSHAP_TRIO_PHASE_BY_CHROM haplotagged (no index)
    parent_haplotagged_bam_ch: Channel<CpgParentBam>  // HIPHASE_TRIO_PARENTS phased
    ref_file: Path
    ref_index_file: Path

    main:
    // The child's haplotagged BAM has no index yet -- index it
    child_cpg_input_ch = child_haplotagged_bam_ch
        .map { c -> record(sample_id: c.child_id, bam: c.haplotagged_bam) }

    child_indexed_ch = samtools_index(child_cpg_input_ch)

    // Combine child + both parents into one (sample_id, bam, bai) stream
    parent_cpg_input_ch = parent_haplotagged_bam_ch
        .map { p -> record(sample_id: p.sample_id, bam: p.haplotagged_bam, bai: p.haplotagged_bai) }

    all_haplotagged_bam_ch = child_indexed_ch.mix(parent_cpg_input_ch)

    cpg_ch = cpg_methylation_calling(
        all_haplotagged_bam_ch,
        ref_file,
        ref_index_file
    )

    emit:
    cpg: Channel<CpgResult> = cpg_ch
}

record CpgChildBam {
    child_id: String
    haplotagged_bam: Path
}

record CpgParentBam {
    sample_id: String
    haplotagged_bam: Path
    haplotagged_bai: Path
}

record CpgResult {
    sample_id: String
    combined_bed: Path
    combined_bed_tbi: Path
    hap1_bed: Path?
    hap1_bed_tbi: Path?
    hap2_bed: Path?
    hap2_bed_tbi: Path?
    combined_bw: Path
    hap1_bw: Path?
    hap2_bw: Path?
}
