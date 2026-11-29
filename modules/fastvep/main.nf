nextflow.enable.types = true

process FASTVEP_ANNOTATE_SINGLETON_VCF {
    tag "${sample_id}"
    container 'docker.io/indapa/fastvep:0.2.0'
    publishDir path: { "${params.fastvep_output_dir}/${sample_id}" }, mode: 'copy', overwrite: true

    cpus 4
    memory 16.GB

    input:
    record(
        sample_id: String,
        vcf: Path
    )
    gff3: Path
    fasta: Path
    sa_files: Bag<Path>

    stage:
    stageAs sa_files, 'sa_dir/*'

    output:
    record(
        sample_id: sample_id,
        annotated_vcf: file("${sample_id}.annotated.vcf.gz")
    )

    topic:
    tuple(task.process, 'fastvep', eval('fastvep --version 2>&1 | grep -oE "[0-9]+[.][0-9]+([.][0-9]+)?" | head -1')) >> 'versions'

    script:
    """
    fastvep \
        annotate \
        --input ${vcf} \
        --gff3 ${gff3} \
        --fasta ${fasta} \
        --sa-dir sa_dir \
        --output ${sample_id}.annotated.vcf.gz
    """

    stub:
    """
    touch ${sample_id}.annotated.vcf.gz
    """
}

process FASTVEP_ANNOTATE_TRIO_VCF {
    container 'docker.io/indapa/fastvep:0.2.0'
    publishDir path: { "${params.fastvep_output_dir}/${family_id}" }, mode: 'copy', overwrite: true
    cpus 4
    memory 16.GB

    input:
    record(
        family_id: String,
        vcf: Path
    )
    gff3: Path
    fasta: Path
    sa_files: Bag<Path>

    stage:
    stageAs sa_files, 'sa_dir/*'

    output:
    record(
        family_id: family_id,
        annotated_vcf: file("${family_id}.annotated.vcf.gz")
    )

    topic:
    tuple(task.process, 'fastvep', eval('fastvep --version 2>&1 | grep -oE "[0-9]+[.][0-9]+([.][0-9]+)?" | head -1')) >> 'versions'

    script:
    """
    fastvep annotate \
        -i ${vcf} \
        -o ${family_id}.annotated.vcf.gz \
        --gff3 ${gff3} \
        --fasta ${fasta} \
        --sa-dir sa_dir \
        --hgvs
    """

    stub:
    """
    touch ${family_id}.annotated.vcf.gz
    """
}
