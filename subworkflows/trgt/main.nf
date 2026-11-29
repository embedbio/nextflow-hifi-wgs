/*
========================================================================================
    MODULE IMPORT
========================================================================================
*/

nextflow.enable.types = true

include { trgt } from '../../modules/pbtools/'


/*
========================================================================================
    SUBWORKFLOW: TRGT gentoyping
========================================================================================
*/

workflow TRGT_GENOTYPING {

    take:
    aligned_bam_ch: Channel<TrgtSample>
    fasta: Path
    fasta_idx: Path
    repeat_bed: Path          // trgt repeats bed
    expected_XY_bed: Path
    expected_XX_bed: Path
    infer_sex_ch: Channel<TrgtInferredSex>  // output of modules/mosdepth/infer_sex process
    max_depth: Integer
    min_read_quality: Float



    main:

    sex_val_ch = infer_sex_ch.map { s ->
        def rows = s.sex_csv.splitCsv() as List<List<String>>  // splitCsv() is untyped

        if (rows.size() <= 1) {
            error("Error: Missing inferred sex information for sample ${s.sample_id}. Expected 'FEMALE' or 'MALE'.")
        }

        def fields = rows[1]
        if (fields.size() <= 3) {
            error("Error: Malformed inferred sex CSV for sample ${s.sample_id}. Could not read sex from line 2, column 4.")
        }

        def sex = fields[3].strip()
        if (sex != 'FEMALE' && sex != 'MALE') {
            error("Error: Invalid sex '${sex}' inferred for sample ${s.sample_id}. Expected 'FEMALE' or 'MALE'.")
        }
        record(sample_id: s.sample_id, sex: sex)
    }

    trgt_input_ch = aligned_bam_ch.join(sex_val_ch, by: 'sample_id')

    trgt_ch = trgt(
        trgt_input_ch,
        fasta,
        fasta_idx,
        repeat_bed,
        expected_XY_bed,
        expected_XX_bed,
        max_depth,
        min_read_quality
    )

    emit:
    trgt: Channel<TrgtResult> = trgt_ch
}

record TrgtSample {
    sample_id: String
    bam: Path
    bai: Path
}

record TrgtInferredSex {
    sample_id: String
    sex_csv: Path
}

record TrgtResult {
    sample_id: String
    repeat_vcf: Path
    repeat_vcf_tbi: Path
    spanning_bam: Path
    spanning_bai: Path
    dropouts: Path
    stats: Path
}
