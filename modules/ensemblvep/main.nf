nextflow.enable.types = true

process annotate_vep {
    tag "${sample_id}"
    container 'ensemblorg/ensembl-vep:latest'
    containerOptions "--user \$(id -u):\$(id -g)"
    publishDir path: { "${params.vep_output_dir}/${sample_id}" }, mode: 'copy', overwrite: true

    input:
    record(
        sample_id: String,
        phased_vcf: Path,
        phased_tbi: Path
    )
    pigeon_gtf: Path
    pigeon_tbi: Path
    reference: Path
    reference_fai: Path

    stage:
    stageAs reference, 'reference.fasta'
    stageAs reference_fai, 'reference.fasta.fai'

    output:
    record(
        sample_id: sample_id,
        vep_vcf: file("${sample_id}.phased.vep.vcf.gz"),
        vep_vcf_tbi: file("${sample_id}.phased.vep.vcf.gz.tbi")
    )

    topic:
    tuple(task.process, 'ensembl-vep', eval('vep --help 2>/dev/null | grep -oE "[0-9]+[.][0-9]+([.][0-9]+)?" | head -1')) >> 'versions'

    script:
    def outfile = "${sample_id}.phased.vep.vcf.gz"
    def warning_file = "${sample_id}.vep_warnings.txt"

    """
    vep -i ${phased_vcf} \
        -o ${outfile} \
        --format vcf \
        --vcf \
        --compress_output bgzip \
        --fork ${task.cpus} \
        --gtf ${pigeon_gtf} \
        --fasta reference.fasta \
        --force_overwrite \
        --warning_file ${warning_file} \
        --no_stats

    tabix -p vcf ${outfile}
    """
}
