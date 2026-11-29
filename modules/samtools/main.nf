nextflow.enable.types = true

process slice_trio_bams_by_interval {
    tag "${family_id} - ${interval_bed.baseName}"

    container 'community.wave.seqera.io/library/samtools:1.21--0d76da7c3cf7751c'

    input:
    record(
        family_id: String,
        child_id: String, child_bam: Path, child_bai: Path,
        p1_id: String,    p1_bam: Path,    p1_bai: Path,
        p2_id: String,    p2_bam: Path,    p2_bai: Path,
        interval_bed: Path
    )

    output:
    record(
        family_id: family_id,
        child_id: child_id, child_bam: file("${interval_bed.baseName}.child.bam"), child_bai: file("${interval_bed.baseName}.child.bam.bai"),
        p1_id: p1_id,       p1_bam: file("${interval_bed.baseName}.p1.bam"),       p1_bai: file("${interval_bed.baseName}.p1.bam.bai"),
        p2_id: p2_id,       p2_bam: file("${interval_bed.baseName}.p2.bam"),       p2_bai: file("${interval_bed.baseName}.p2.bam.bai"),
        interval_bed: interval_bed
    )

    topic:
    tuple(task.process, 'samtools', eval('samtools --version 2>&1 | grep -oE "[0-9]+[.][0-9]+([.][0-9]+)?" | head -1')) >> 'versions'

    script:
    """
    # generation of regional mini-BAMs
    samtools view -@ ${task.cpus} -b -M -L ${interval_bed} ${child_bam} > ${interval_bed.baseName}.child.bam
    samtools view -@ ${task.cpus} -b -M -L ${interval_bed} ${p1_bam} > ${interval_bed.baseName}.p1.bam
    samtools view -@ ${task.cpus} -b -M -L ${interval_bed} ${p2_bam} > ${interval_bed.baseName}.p2.bam


    samtools index ${interval_bed.baseName}.child.bam
    samtools index ${interval_bed.baseName}.p1.bam
    samtools index ${interval_bed.baseName}.p2.bam
    """

    stub:
    """
    touch ${interval_bed.baseName}.child.bam
    touch ${interval_bed.baseName}.child.bam.bai
    touch ${interval_bed.baseName}.p1.bam
    touch ${interval_bed.baseName}.p1.bam.bai
    touch ${interval_bed.baseName}.p2.bam
    touch ${interval_bed.baseName}.p2.bam.bai
    """
}

process slice_singleton_bam_by_interval {
    tag "${sample_id} - ${interval_bed.baseName}"
    container 'community.wave.seqera.io/library/samtools:1.21--0d76da7c3cf7751c'

    cpus 4
    memory 8.GB

    input:
    record(
        sample_id: String,
        bam: Path,
        bai: Path,
        interval_bed: Path
    )

    output:
    record(
        sample_id: sample_id,
        bam: file("${sample_id}.${interval_bed.baseName}.bam"),
        bai: file("${sample_id}.${interval_bed.baseName}.bam.bai"),
        interval_bed: interval_bed
    )

    topic:
    tuple(task.process, 'samtools', eval('samtools --version 2>&1 | grep -oE "[0-9]+[.][0-9]+([.][0-9]+)?" | head -1')) >> 'versions'

    script:
    """
    # Slice mini-BAM using multi-region matching (-M) against the interval BED
    samtools view -@ ${task.cpus} -b -M -L ${interval_bed} ${bam} > ${sample_id}.${interval_bed.baseName}.bam

    # Index the regional mini-BAM
    samtools index -@ ${task.cpus} ${sample_id}.${interval_bed.baseName}.bam
    """

    stub:
    """
    touch ${sample_id}.${interval_bed.baseName}.bam
    touch ${sample_id}.${interval_bed.baseName}.bam.bai
    """
}


process downsample {

    cpus 4
    memory 4.GB

    tag "${sample_id}"

    publishDir path: { "${params.downsample_output_dir}/${sample_id}" }, mode: 'copy', overwrite: true
    container 'community.wave.seqera.io/library/samtools:1.21--0d76da7c3cf7751c'

    input:
    record(
        sample_id: String,
        coverage: String,
        frac: String,
        bam: Path
    )

    output:
    record(
        sample_id: sample_id,
        downsampled_bam: file("${sample_id}.${coverage}x.bam")
    )

    topic:
    tuple(task.process, 'samtools', eval('samtools --version 2>&1 | grep -oE "[0-9]+[.][0-9]+([.][0-9]+)?" | head -1')) >> 'versions'

    script:
    """
    samtools view -h -s 42.${frac} -b -@ ${task.cpus} -o ${sample_id}.${coverage}x.bam  ${bam}
    """

    stub:
    """
    touch ${sample_id}.${coverage}x.bam
    """
}



process bam_stats {

    /* generate stats for the bam file */

    cpus 2
    memory 2.GB

    tag "${sample_id}"

    publishDir path: { "${params.bam_stats_output_dir}/${sample_id}" }, mode: 'copy', overwrite: true

    container 'community.wave.seqera.io/library/samtools:1.21--0d76da7c3cf7751c'

    input:
    record(
        sample_id: String,
        bam: Path
    )

    output:
    record(
        sample_id: sample_id,
        stats: file("${bam.name}.stats")
    )

    topic:
    tuple(task.process, 'samtools', eval('samtools --version 2>&1 | grep -oE "[0-9]+[.][0-9]+([.][0-9]+)?" | head -1')) >> 'versions'

    script:
    """

    samtools stats --threads ${task.cpus} ${bam} > ${bam}.stats

    """

    stub:
    """

    touch ${bam}.stats

    """
}



process samtools_index {
    tag "${sample_id}"
    container "quay.io/biocontainers/samtools:1.19.2--h50ea8bc_0" // or any container with samtools

    input:
    record(
        sample_id: String,
        bam: Path
    )

    output:
    record(
        sample_id: sample_id,
        bam: bam,
        bai: file("${bam.name}.bai")
    )

    topic:
    tuple(task.process, 'samtools', eval('samtools --version 2>&1 | grep -oE "[0-9]+[.][0-9]+([.][0-9]+)?" | head -1')) >> 'versions'

    script:
    """
    samtools index ${bam}
    """

    stub:
    """
    touch ${bam}.bai
    """
}
