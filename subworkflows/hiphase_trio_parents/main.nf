nextflow.enable.types = true

include { hiphase_small_variants } from '../../modules/pbtools'

// Runs the existing per-sample hiphase_small_variants process on just the two
// parents of a trio, using each parent's own DeepTrio-called small-variant VCF
// (read-backed phasing, independent of the child's PED-based WhatsHap phase)
// to emit a phased VCF + haplotagged BAM per parent.
workflow HIPHASE_TRIO_PARENTS {

    take:
    deeptrio_vcf_ch: Channel<HiphaseTrioVcf>  // per-sample DeepTrio VCFs, with each sample's role
    aligned_bam_ch: Channel<HiphaseTrioBam>   // per-sample aligned BAMs
    ref_file: Path
    ref_index_file: Path

    main:
    // Keep only parent1/parent2 samples -- hiphase here phases each parent
    // independently, one sample at a time
    hiphase_input_ch = deeptrio_vcf_ch
        .filter { s -> s.role == 'parent1' || s.role == 'parent2' }
        .join(aligned_bam_ch, by: 'sample_id')

    hiphase_ch = hiphase_small_variants(
        hiphase_input_ch,
        ref_file,
        ref_index_file
    )

    emit:
    phased: Channel<HiphaseParent> = hiphase_ch
}

record HiphaseTrioVcf {
    sample_id: String
    role: String
    vcf: Path
    vcf_tbi: Path
}

record HiphaseTrioBam {
    sample_id: String
    bam: Path
    bai: Path
}

record HiphaseParent {
    sample_id: String
    phased_vcf: Path
    phased_vcf_tbi: Path
    haplotagged_bam: Path
    haplotagged_bai: Path
    stats: Path
    blocks: Path
    summary: Path
}
