nextflow.enable.types = true

include { sawfish_discover; sawfish_joint_call } from '../../modules/pbtools'

// Runs sawfish's two-step trio/pedigree workflow (per PacBio's user guide:
// https://github.com/PacificBiosciences/sawfish/blob/main/docs/user_guide.md):
//   1. `discover` independently per sample
//   2. `joint-call` across all discover directories for a family
// sawfish tracks each sample's expected copy number independently through
// joint-call, so mixed-sex trios (e.g. an XX mother/father and XY child) are
// handled correctly without any special-casing here.
workflow SAWFISH_TRIO {

    take:
    aligned_bam_ch: Channel<SawfishSample>       // one record per trio member
    infer_sex_ch: Channel<SawfishInferredSex>    // output of modules/mosdepth/infer_sex
    expected_XY_bed: Path                        // expected-cn BED for XY samples
    expected_XX_bed: Path                        // expected-cn BED for XX samples
    excluded_bed: Path                           // CNV-excluded regions BED
    ref_file: Path
    ref_index_file: Path

    main:
    // 1. Resolve each sample's expected-cn BED from its inferred sex
    expected_bed_ch = infer_sex_ch.map { s ->
        def rows = s.sex_csv.splitCsv() as List<List<String>>  // splitCsv() is untyped
        if (rows.size() <= 1) {
            error("Error: Missing inferred sex information for sample ${s.sample_id}.")
        }
        def sex = rows[1][3].strip()
        def expected_bed = (sex == 'FEMALE') ? expected_XX_bed :
                           (sex == 'MALE')   ? expected_XY_bed : null
        if (!expected_bed) {
            error("Error: Invalid sex '${sex}' inferred for sample ${s.sample_id}. Expected 'FEMALE' or 'MALE'.")
        }
        record(sample_id: s.sample_id, expected_bed: expected_bed)
    }

    // 2. Per-sample discovery -- independent per sample, runs in parallel
    sawfish_in_ch = aligned_bam_ch.join(expected_bed_ch, by: 'sample_id')

    discover_ch = sawfish_discover(
        sawfish_in_ch,
        excluded_bed,
        ref_file,
        ref_index_file
    )

    // 3. Regroup each family's discover directories for joint genotyping
    sawfish_joint_input_ch = discover_ch
        .join(aligned_bam_ch, by: 'sample_id')
        .map { s -> tuple(s.family_id, s.discover_dir) }
        .groupBy()
        .map { family_id, dirs -> record(family_id: family_id, all_discover_dirs: dirs.toList()) }

    // 4. Multi-sample joint-call per family
    joint_ch = sawfish_joint_call(sawfish_joint_input_ch)

    emit:
    discover: Channel<SawfishDiscovery> = discover_ch  // one record per sample
    joint: Channel<SawfishJointCall> = joint_ch        // one record per family
}

record SawfishSample {
    family_id: String
    sample_id: String
    bam: Path
    bai: Path
}

record SawfishInferredSex {
    sample_id: String
    sex_csv: Path
}

record SawfishDiscovery {
    sample_id: String
    discover_dir: Path
}

record SawfishJointCall {
    family_id: String
    joint_dir: Path
}
