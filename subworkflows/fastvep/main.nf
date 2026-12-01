/*
========================================================================================
    MODULE IMPORT
========================================================================================
*/

nextflow.enable.types = true

include { FASTVEP_ANNOTATE_SINGLETON_VCF } from '../../modules/fastvep/'

/*
========================================================================================
    SUBWORKFLOW: FASTVEP_ANNOTATE_WGS
========================================================================================
*/
workflow FASTVEP_ANNOTATE_WGS {

    take:
    vcf_ch: Channel<FastvepInput>
    gff3: Path
    fasta: Path
    sa_files: Value<Bag<Path>>  // FastVEP SA files, staged into sa_dir/

    main:
    annotated_ch = FASTVEP_ANNOTATE_SINGLETON_VCF(
        vcf_ch,
        gff3,
        fasta,
        sa_files
    )

    emit:
    annotated: Channel<FastvepAnnotated> = annotated_ch
}

record FastvepInput {
    sample_id: String
    vcf: Path
}

record FastvepAnnotated {
    sample_id: String
    annotated_vcf: Path
}
