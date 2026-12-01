nextflow.enable.types = true

include { SPLIT_TRIO_VCF_BY_SAMPLE }      from '../../modules/whatshap'
include { FASTVEP_ANNOTATE_SINGLETON_VCF } from '../../modules/fastvep'

// Splits the WhatsHap trio-phased VCF back into one VCF per individual
// (proband + both parents), then annotates each individually-phased VCF with
// FastVEP.
workflow FASTVEP_ANNOTATE_TRIO_INDIVIDUALS {

    take:
    phased_vcf_ch: Channel<TrioPhasedVcf>  // e.g. WHATSHAP_TRIO_PHASE_BY_CHROM phased_vcf
    trio_ch: Channel<TrioSampleIds>        // e.g. the assembled trio records
    gff3: Path
    fasta: Path
    sa_files: Value<Bag<Path>>             // FastVEP SA files, staged into sa_dir/

    main:
    // Only the sample IDs are needed to split the joint VCF
    split_input_ch = phased_vcf_ch
        .join(trio_ch, by: 'family_id')
        .map { t ->
            record(
                family_id: t.family_id,
                vcf: t.phased_vcf, vcf_tbi: t.phased_vcf_tbi,
                child_id: t.child_id, p1_id: t.p1_id, p2_id: t.p2_id
            )
        }

    split_ch = SPLIT_TRIO_VCF_BY_SAMPLE(split_input_ch)

    individual_vcfs_ch = split_ch
        .flatMap { s ->
            [
                record(sample_id: s.child_id, vcf: s.child_vcf),
                record(sample_id: s.p1_id,    vcf: s.p1_vcf),
                record(sample_id: s.p2_id,    vcf: s.p2_vcf)
            ]
        }

    annotated_ch = FASTVEP_ANNOTATE_SINGLETON_VCF(
        individual_vcfs_ch,
        gff3,
        fasta,
        sa_files
    )

    emit:
    annotated: Channel<TrioIndividualAnnotated> = annotated_ch
}

record TrioPhasedVcf {
    family_id: String
    phased_vcf: Path
    phased_vcf_tbi: Path
}

record TrioSampleIds {
    family_id: String
    child_id: String
    p1_id: String
    p2_id: String
}

record TrioIndividualAnnotated {
    sample_id: String
    annotated_vcf: Path
}
