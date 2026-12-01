nextflow.enable.types = true

process PARSE_SAMTOOLS_STATS {

    /* parse samtools stats file and extract key stats including total_bases */

    cpus 1
    memory 2.GB

    tag "${sample_id}"

    publishDir path: { "${params.bam_stats_output_dir}/${sample_id}" }, mode: 'copy', overwrite: true

    container 'indapa/hifi-wgs-pipeline:latest' // Update with your actual Docker Hub username

    input:
    record(
        sample_id: String,
        stats: Path
    )

    output:
    record(
        sample_id: sample_id,
        metrics: file("${sample_id}.aligned.bam.stats.csv")
    )

    script:
    """
    parse-alignment-stats.py -statsfile ${stats} -sample_id ${sample_id}
    """

    stub:
    """
    touch ${sample_id}.aligned.bam.stats.csv
    """
}
