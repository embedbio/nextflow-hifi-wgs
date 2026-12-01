#!/usr/bin/env nextflow

nextflow.enable.types = true

include { cpg_methylation_calling; sawfish_discover; sawfish_joint_call; hiphase_small_variants } from './modules/pbtools'

include { bam_stats; samtools_index } from './modules/samtools'

include { WHATSHAP_TRIO_PHASE_BY_CHROM } from './subworkflows/whatshap_trio_phase_by_chrom'
include { CONCAT_AND_SPLIT_WGS } from './subworkflows/concat_and_split_wgs'
include { GLNEXUS_TRIO }         from './subworkflows/glnexus_trio_merge'
include { PBMM2_SPOT_WGS } from './subworkflows/reference_alignment'
include {FASTVEP_ANNOTATE_WGS} from './subworkflows/fastvep'
include {DEEPVARIANT_SINGLETON_WGS; DEEPVARIANT_SINGLETON_WGS_PARABRICKS} from './subworkflows/deepvariant_singleton_wgs'
include { DEEPTRIO_WGS } from './subworkflows/deeptrio_wgs'
include { SAWFISH_TRIO } from './subworkflows/sawfish_trio'
include { HIPHASE_TRIO_PARENTS } from './subworkflows/hiphase_trio_parents'
include { CPG_TRIO_METHYLATION } from './subworkflows/cpg_trio_methylation'
include { FASTVEP_ANNOTATE_TRIO_INDIVIDUALS } from './subworkflows/fastvep_trio_individuals'
include { TRGT_GENOTYPING } from './subworkflows/trgt'

include { mosdepth_run; infer_sex; plot_dist_coverage } from './modules/mosdepth'


// =========================================================================
//  PIPELINE PARAMETERS
// =========================================================================

params {
    // Print the available workflows and exit
    help: Boolean = false

    // Workflow to run: WGS_SINGLETON (default), POST_ALIGNMENT_ONLY, WGS_TRIO,
    // WGS_TRIO_ALIGNED or TRIO_FROM_DEEPTRIO
    entry: String = 'WGS_SINGLETON'

    // --- Samplesheets (only the one for the selected entry is required) ---

    // WGS_SINGLETON: sample_id, bam_file (unaligned)
    // POST_ALIGNMENT_ONLY: sample_id, bam_file, bai_file (aligned)
    samplesheet: Path?

    // WGS_TRIO: family_id, sample_id, role, bam (unaligned)
    trio_samplesheet: Path?

    // WGS_TRIO_ALIGNED: family_id, sample_id, role, aligned_bam, aligned_bai
    trio_aligned_samplesheet: Path?

    // TRIO_FROM_DEEPTRIO: family_id, sample_id, role, aligned_bam, aligned_bai, vcf, vcf_tbi, gvcf, gvcf_tbi
    trio_gvcf_samplesheet: Path?

    // --- Reference ---

    // Reference FASTA and its .fai. Their defaults are set in nextflow.config,
    // because the .fai defaults to "<reference>.fai".
    reference: Path
    reference_index: Path

    // pbmm2 index, used by WGS_TRIO (WGS_SINGLETON aligns against the FASTA)
    mmi: Path = 's3://aindap-pb-resources/human_GRCh38_no_alt_analysis_set.mmi'

    // --- sawfish2 and TRGT resources ---
    trgt_repeats_bed: Path = 's3://pacbio-datasets/resources/adotto_strchive_20250827.hg38.bed.gz'
    expected_XX_bed: Path = 's3://pacbio-datasets/resources/expected_cn/expected_cn.hg38.XX.bed'
    expected_XY_bed: Path = 's3://pacbio-datasets/resources/expected_cn/expected_cn.hg38.XY.bed'
    excluded_bed: Path = 's3://pacbio-datasets/resources/cnv_excluded_regions/annotation_and_common_cnv.hg38.bed.gz'
    trgt_max_depth: Integer = 50
    trgt_min_mapq: Float = 0.98

    // Directory of DeepTrio interval BED chunks (trio entries)
    intervals_dir: Path = 's3://pacbio-datasets/resources/deepvariant-regions-chunks'

    // --- FastVEP resources ---

    // Directory of FastVEP supplementary annotation (SA) files
    fastvep_sa_dir: Path = 's3://pacbio-datasets/resources/fastvep/SA_files/'
    fastvep_gff: Path = 's3://pacbio-datasets/resources/fastvep/GFFs/gencode.v50.annotation.gff3.gz'

    // Directory of DeepVariant interval BED chunks (singleton entries)
    bed_dir: Path = 's3://pacbio-datasets/resources/deepvariant-regions-chunks'

    // --- GLnexus / WhatsHap ---
    glnexus_region_bed: Path = 's3://pacbio-datasets/resources/glnexus/all_contigs.bed'

    // Chromosomes to joint-call and phase
    chromosomes: List<String> = (1..22).collect { chr -> "chr${chr}" } + ['chrX', 'chrY']

    // Root output directory. Its default is set in nextflow.config, where the
    // per-tool output directories are derived from it.
    output_dir: String
}


// =========================================================================
//  ENTRY WORKFLOW
// =========================================================================

workflow {
    main:
    if (params.help) {
        println """
        Available workflows (select one with --entry):
        1. WGS_SINGLETON (default): nextflow run main.nf --samplesheet samples.csv
           Performs read alignment and post-alignment analyses on singletons.
        2. POST_ALIGNMENT_ONLY: nextflow run main.nf --entry POST_ALIGNMENT_ONLY --samplesheet samples.csv
           Runs post-alignment singletons analyses on pre-aligned BAMs.
        3. WGS_TRIO: nextflow run main.nf --entry WGS_TRIO --trio_samplesheet trios.csv
           Performs alignment, DeepTrio, Phasing, CpG, and SV calls on unaligned trio inputs.
        4. WGS_TRIO_ALIGNED: nextflow run main.nf --entry WGS_TRIO_ALIGNED --trio_aligned_samplesheet trios.csv
           Performs DeepTrio and downstream pipelines on pre-aligned trio inputs.
        5. TRIO_FROM_DEEPTRIO: nextflow run main.nf --entry TRIO_FROM_DEEPTRIO --trio_gvcf_samplesheet trios.csv
           Runs GLnexus joint calling, WhatsHap trio phasing, FastVEP annotation, HiPhase parent phasing,
           and CpG methylation on existing DeepTrio VCFs/gVCFs + pre-aligned BAMs.
        """.stripIndent()
    }
    else {
        if (params.entry == 'WGS_TRIO_ALIGNED') {
            WGS_TRIO_ALIGNED(required_samplesheet(params.trio_aligned_samplesheet, 'trio_aligned_samplesheet'), params)
        }
        else if (params.entry == 'WGS_TRIO') {
            WGS_TRIO(required_samplesheet(params.trio_samplesheet, 'trio_samplesheet'), params.mmi, params)
        }
        else if (params.entry == 'TRIO_FROM_DEEPTRIO') {
            TRIO_FROM_DEEPTRIO(required_samplesheet(params.trio_gvcf_samplesheet, 'trio_gvcf_samplesheet'), params)
        }
        else if (params.entry == 'POST_ALIGNMENT_ONLY') {
            POST_ALIGNMENT_ONLY(required_samplesheet(params.samplesheet, 'samplesheet'), params)
        }
        else {
            WGS_SINGLETON(required_samplesheet(params.samplesheet, 'samplesheet'), params)
        }

        // Every process emits tuple(process, tool, version) to the 'versions' topic;
        // dedupe across tasks and write one TSV for the whole run.
        // channel.topic() is untyped, hence the coercion.
        (channel.topic('versions') as Channel<Tuple<String,String,String>>)
            .unique()
            .map { proc, tool, version -> "${proc.tokenize(':').last()}\t${tool}\t${version}" }
            .collectFile(
                name: 'software_versions.tsv',
                storeDir: "${params.output_dir}/pipeline_info",
                seed: "process\ttool\tversion",
                newLine: true,
                sort: true
            )
    }
}


// =========================================================================
//  WORKFLOW: SINGLETON ENTRYPOINTS
// =========================================================================

// --- Starts from raw unaligned BAMs ---
workflow WGS_SINGLETON {
    take:
    samplesheet: Path   // sample_id, bam_file
    opts: PostAlignmentParams

    main:
    unaligned_bam_ch = channel.of(samplesheet)
        .flatMap { csv -> csv.splitCsv(header: true) }
        .map { row -> record(sample_id: row.sample_id, unaligned_bam: file(row.bam_file)) }

    /* read alignment */
    aligned_bam_ch = PBMM2_SPOT_WGS(opts.reference, unaligned_bam_ch)

    /* post alignment */
    POST_ALIGNMENT(aligned_bam_ch, opts)
}

// --- Starts from pre-aligned BAMs ---
workflow POST_ALIGNMENT_ONLY {
    take:
    samplesheet: Path   // sample_id, bam_file, bai_file
    opts: PostAlignmentParams

    main:
    aligned_bam_ch = channel.of(samplesheet)
        .flatMap { csv -> csv.splitCsv(header: true) }
        .map { row -> record(sample_id: row.sample_id, bam: file(row.bam_file), bai: file(row.bai_file)) }

    POST_ALIGNMENT(aligned_bam_ch, opts)
}


// =========================================================================
//  SUB-WORKFLOW: SINGLETON POST ALIGNMENT
// =========================================================================

workflow POST_ALIGNMENT {
    take:
    aligned_bam_ch: Channel<SingletonBam>
    opts: PostAlignmentParams

    main:
    bam_stats(aligned_bam_ch)

    mosdepth_ch = mosdepth_run(aligned_bam_ch)
    inferred_sex_ch = infer_sex(mosdepth_ch)

    plot_dist_coverage(mosdepth_ch)

    // Call singletons variant calling subworkflow (50MB shards + concat)
    variants_ch = DEEPVARIANT_SINGLETON_WGS(
        opts.reference,
        opts.reference_index,
        aligned_bam_ch,
        channel.fromPath("${opts.bed_dir.toUriString()}/*.bed")
    )

    hiphase_ch = hiphase_small_variants(
        aligned_bam_ch.join(variants_ch, by: 'sample_id'),
        opts.reference,
        opts.reference_index
    )

    FASTVEP_ANNOTATE_WGS(
        hiphase_ch.map { h -> record(sample_id: h.sample_id, vcf: h.phased_vcf) },
        opts.fastvep_gff,
        opts.reference,
        channel.fromPath("${opts.fastvep_sa_dir.toUriString()}/*").collect() // Staged into sa_dir/*
    )

    cpg_methylation_calling(
        hiphase_ch.map { h -> record(sample_id: h.sample_id, bam: h.haplotagged_bam, bai: h.haplotagged_bai) },
        opts.reference,
        opts.reference_index
    )

    expected_bed_ch = inferred_sex_ch.map { s ->
        def rows = s.sex_csv.splitCsv() as List<List<String>>  // splitCsv() is untyped
        def sex = rows.size() > 1 ? rows[1][3].strip() : 'UNKNOWN'

        if (sex != 'FEMALE' && sex != 'MALE') {
            error("Error: Invalid sex '${sex}' inferred for sample ${s.sample_id}.")
        }
        record(sample_id: s.sample_id, expected_bed: sex == 'FEMALE' ? opts.expected_XX_bed : opts.expected_XY_bed)
    }

    discover_ch = sawfish_discover(
        aligned_bam_ch.join(expected_bed_ch, by: 'sample_id'),
        opts.excluded_bed,
        opts.reference,
        opts.reference_index
    )

    // Joint-call every singleton's discover directory together. The joint call
    // is named after the sample IDs (just the sample ID when there is one sample).
    joint_call_input_ch = discover_ch
        .collect()
        .map { samples ->
            def sorted_samples = samples.toSorted { a, b -> a.sample_id <=> b.sample_id }
            record(
                family_id: sorted_samples.collect { d -> d.sample_id }.join('_'),
                all_discover_dirs: sorted_samples.collect { d -> d.discover_dir }.toList()
            )
        }

    sawfish_joint_call(joint_call_input_ch)

    TRGT_GENOTYPING(
        aligned_bam_ch,
        opts.reference,
        opts.reference_index,
        opts.trgt_repeats_bed,
        opts.expected_XY_bed,
        opts.expected_XX_bed,
        inferred_sex_ch,
        opts.trgt_max_depth,
        opts.trgt_min_mapq
    )
}


// =========================================================================
//  WORKFLOW: TRIO ANALYSIS ENTRYPOINTS
// =========================================================================

// --- Entrypoint 1: Starts from Raw Unaligned BAMs ---
workflow WGS_TRIO {
    take:
    samplesheet: Path   // family_id, sample_id, role, bam
    mmi: Path
    opts: TrioParams

    main:
    raw_samples_ch = channel.of(samplesheet)
        .flatMap { csv -> csv.splitCsv(header: true) }
        .map { row ->
            record(family_id: row.family_id, sample_id: row.sample_id, role: row.role, unaligned_bam: file(row.bam))
        }

    aligned_bam_ch = PBMM2_SPOT_WGS(mmi, raw_samples_ch)

    // One record per trio member, with its aligned BAM
    members_ch = raw_samples_ch
        .map { s -> record(family_id: s.family_id, sample_id: s.sample_id, role: s.role) }
        .join(aligned_bam_ch, by: 'sample_id')

    RUN_TRIO_PIPELINE(ASSEMBLE_TRIOS(members_ch), members_ch, opts)
}

// --- Entrypoint 2: Starts from Pre-Aligned BAMs ---
workflow WGS_TRIO_ALIGNED {
    take:
    samplesheet: Path   // family_id, sample_id, role, aligned_bam, aligned_bai
    opts: TrioParams

    main:
    members_ch = channel.of(samplesheet)
        .flatMap { csv -> csv.splitCsv(header: true) }
        .map { row ->
            record(
                family_id: row.family_id,
                sample_id: row.sample_id,
                role: row.role,
                bam: file(row.aligned_bam),
                bai: file(row.aligned_bai)
            )
        }

    RUN_TRIO_PIPELINE(ASSEMBLE_TRIOS(members_ch), members_ch, opts)
}

// --- Entrypoint 3: Starts from existing DeepTrio VCFs/gVCFs + pre-aligned BAMs ---
// Runs GLnexus joint calling -> WhatsHap trio phasing -> FastVEP annotation,
// plus HiPhase read-backed phasing of the parents -> CpG methylation (child + parents).
workflow TRIO_FROM_DEEPTRIO {
    take:
    samplesheet: Path   // family_id, sample_id, role, aligned_bam, aligned_bai, vcf, vcf_tbi, gvcf, gvcf_tbi
    opts: TrioFromDeeptrioParams

    main:
    members_ch = channel.of(samplesheet)
        .flatMap { csv -> csv.splitCsv(header: true) }
        .map { row ->
            record(
                family_id: row.family_id,
                sample_id: row.sample_id,
                role: row.role,
                bam: file(row.aligned_bam),
                bai: file(row.aligned_bai),
                vcf: file(row.vcf),
                vcf_tbi: file(row.vcf_tbi),
                gvcf: file(row.gvcf),
                gvcf_tbi: file(row.gvcf_tbi)
            )
        }

    trio_ch = ASSEMBLE_TRIOS(members_ch)

    joint_vcf_ch = GLNEXUS_TRIO(
        members_ch,
        channel.fromList(opts.chromosomes),
        opts.glnexus_region_bed
    )

    whatshap = WHATSHAP_TRIO_PHASE_BY_CHROM(
        joint_vcf_ch,
        trio_ch,
        opts.reference,
        opts.reference_index,
        channel.fromList(opts.chromosomes)
    )

    FASTVEP_ANNOTATE_TRIO_INDIVIDUALS(
        whatshap.phased_vcf,
        trio_ch,
        opts.fastvep_gff,
        opts.reference,
        channel.fromPath("${opts.fastvep_sa_dir.toUriString()}/*").collect()
    )

    // Read-backed phasing + haplotagging for each parent independently
    parents_phased_ch = HIPHASE_TRIO_PARENTS(
        members_ch,
        members_ch,
        opts.reference,
        opts.reference_index
    )

    // CpG methylation calling on the haplotagged child + parent BAMs
    CPG_TRIO_METHYLATION(
        whatshap.haplotagged,
        parents_phased_ch,
        opts.reference,
        opts.reference_index
    )
}

// =========================================================================
//  SUB-WORKFLOW: SHARED TRIO DOWNSTREAM ENGINE
// =========================================================================

workflow RUN_TRIO_PIPELINE {
    take:
    trio_ch: Channel<Trio>            // one record per family
    members_ch: Channel<TrioMember>   // one record per trio member
    opts: TrioParams

    main:

    // 1. Load all interval BED files from the specified directory
    raw_intervals_ch = channel.fromPath("${opts.intervals_dir.toUriString()}/*.bed")

    // 2. Filter to autosomes + X/Y chunks
    intervals_ch = raw_intervals_ch.filter { f -> f.baseName ==~ /^chr([1-9]|1[0-9]|2[0-2]|[XY])_.*/ }

    // Run DeepTrio end-to-end: 50MB scatter -> per-chromosome merge -> genome-wide merge
    deeptrio_ch = DEEPTRIO_WGS(
        opts.reference,
        opts.reference_index,
        trio_ch,
        intervals_ch
    )

    // Attach each sample's role to its DeepTrio VCF + gVCF
    deeptrio_samples_ch = deeptrio_ch.join(
        members_ch.map { m -> record(sample_id: m.sample_id, role: m.role) },
        by: 'sample_id'
    )

    // Joint-call each family per chromosome, then merge into one VCF per family
    joint_vcf_ch = GLNEXUS_TRIO(
        deeptrio_samples_ch,
        channel.fromList(opts.chromosomes),
        opts.glnexus_region_bed
    )

    // Phase each family's joint-called VCF by chromosome, then concatenate back together
    whatshap = WHATSHAP_TRIO_PHASE_BY_CHROM(
        joint_vcf_ch,
        trio_ch,
        opts.reference,
        opts.reference_index,
        channel.fromList(opts.chromosomes)
    )

    // Split the trio-phased VCF back into per-individual VCFs and annotate each with FastVEP
    FASTVEP_ANNOTATE_TRIO_INDIVIDUALS(
        whatshap.phased_vcf,
        trio_ch,
        opts.fastvep_gff,
        opts.reference,
        channel.fromPath("${opts.fastvep_sa_dir.toUriString()}/*").collect()
    )

    // Read-backed phasing + haplotagging for each parent independently
    parents_phased_ch = HIPHASE_TRIO_PARENTS(
        deeptrio_samples_ch,
        members_ch,
        opts.reference,
        opts.reference_index
    )

    // CpG methylation calling on the haplotagged child + parent BAMs
    CPG_TRIO_METHYLATION(
        whatshap.haplotagged,
        parents_phased_ch,
        opts.reference,
        opts.reference_index
    )

    // Structural variants: per-sample discovery + joint genotyping per family (sawfish)
    mosdepth_ch = mosdepth_run(members_ch)
    inferred_sex_ch = infer_sex(mosdepth_ch)

    SAWFISH_TRIO(
        members_ch,
        inferred_sex_ch,
        opts.expected_XY_bed,
        opts.expected_XX_bed,
        opts.excluded_bed,
        opts.reference,
        opts.reference_index
    )

    // Tandem repeat genotyping on the non-haplotagged aligned BAMs
    TRGT_GENOTYPING(
        members_ch,
        opts.reference,
        opts.reference_index,
        opts.trgt_repeats_bed,
        opts.expected_XY_bed,
        opts.expected_XX_bed,
        inferred_sex_ch,
        opts.trgt_max_depth,
        opts.trgt_min_mapq
    )
}


// =========================================================================
//  HELPERS
// =========================================================================

// Fail with a clear message when the selected entry's samplesheet is missing
def required_samplesheet(samplesheet: Path?, name: String) -> Path {
    if (!samplesheet) {
        error("Parameter '${name}' is required for --entry ${params.entry}")
    }
    return samplesheet
}

// Regroup per-member records into one record per family, keyed by role
workflow ASSEMBLE_TRIOS {
    take:
    members_ch: Channel<TrioMember>

    main:
    trio_ch = members_ch
        .map { m -> tuple(m.family_id, m) }
        .groupBy()
        .map { family_id, members ->
            def c  = members.find { m -> m.role == 'child' }
            def p1 = members.find { m -> m.role == 'parent1' }
            def p2 = members.find { m -> m.role == 'parent2' }

            record(
                family_id: family_id,
                child_id: c.sample_id, child_bam: c.bam, child_bai: c.bai,
                p1_id: p1.sample_id,   p1_bam: p1.bam,   p1_bai: p1.bai,
                p2_id: p2.sample_id,   p2_bam: p2.bam,   p2_bai: p2.bai
            )
        }

    emit:
    trios: Channel<Trio> = trio_ch
}


// =========================================================================
//  RECORD TYPES
// =========================================================================

// An aligned singleton sample
record SingletonBam {
    sample_id: String
    bam: Path
    bai: Path
}

// One aligned member of a trio
record TrioMember {
    family_id: String
    sample_id: String
    role: String        // 'child', 'parent1' or 'parent2'
    bam: Path
    bai: Path
}

// A whole trio, with the aligned BAM of each member
record Trio {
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

// Params used by the singleton workflows
record PostAlignmentParams {
    reference: Path
    reference_index: Path
    bed_dir: Path
    fastvep_gff: Path
    fastvep_sa_dir: Path
    expected_XX_bed: Path
    expected_XY_bed: Path
    excluded_bed: Path
    trgt_repeats_bed: Path
    trgt_max_depth: Integer
    trgt_min_mapq: Float
}

// Params used by the trio workflows that run DeepTrio
record TrioParams {
    reference: Path
    reference_index: Path
    intervals_dir: Path
    chromosomes: List<String>
    glnexus_region_bed: Path
    fastvep_gff: Path
    fastvep_sa_dir: Path
    expected_XX_bed: Path
    expected_XY_bed: Path
    excluded_bed: Path
    trgt_repeats_bed: Path
    trgt_max_depth: Integer
    trgt_min_mapq: Float
}

// Params used by TRIO_FROM_DEEPTRIO
record TrioFromDeeptrioParams {
    reference: Path
    reference_index: Path
    chromosomes: List<String>
    glnexus_region_bed: Path
    fastvep_gff: Path
    fastvep_sa_dir: Path
}
