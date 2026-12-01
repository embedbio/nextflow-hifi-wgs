nextflow.enable.types = true

process mosdepth_run {

    tag "${sample_id}"
    publishDir path: { "${params.mosdepth_output_dir}/${sample_id}" }, mode: 'copy', overwrite: true
    container "community.wave.seqera.io/library/mosdepth:0.3.10--259732f342cfce27"

    input:
    record(
        sample_id: String,
        bam: Path,
        bai: Path
    )

    output:
    record(
        sample_id: sample_id,
        global_dist: file("${sample_id}.mosdepth.global.dist.txt"),
        summary: file("${sample_id}.mosdepth.summary.txt"),
        region_dist: file("${sample_id}.mosdepth.region.dist.txt"),
        regions_bed: file("${sample_id}.regions.bed.gz"),
        regions_bed_csi: file("${sample_id}.regions.bed.gz.csi")
    )

    topic:
    tuple(task.process, 'mosdepth', eval('mosdepth --version 2>&1 | grep -oE "[0-9]+[.][0-9]+([.][0-9]+)?" | head -1')) >> 'versions'

    script:
    def args = task.cpus > 1 ? "--threads ${task.cpus - 1}" : ""
    def prefix = "${sample_id}"
    """
    mosdepth --version

    mosdepth \
        ${args} \
        -n \
        --fast-mode \
        --by 10000 \
        ${prefix} \
        ${bam}
    """


   stub:
    """
    touch ${sample_id}.mosdepth.global.dist.txt
    touch ${sample_id}.mosdepth.summary.txt
    touch ${sample_id}.mosdepth.region.dist.txt
    touch ${sample_id}.regions.bed.gz
    touch ${sample_id}.regions.bed.gz.csi
    """
}

process plot_dist_coverage {
    tag "${sample_id}"
    container "indapa/mosdepth-sex:latest"
    publishDir path: { "${params.mosdepth_output_dir}/${sample_id}" }, mode: 'copy', overwrite: true

    input:
    record(
        sample_id: String,
        global_dist: Path
    )

    output:
    record(
        sample_id: sample_id,
        dist_plot: file("${sample_id}.dist.html")
    )


    script:
    """
    python3 /opt/bin/plot-dist.py -o ${sample_id}.dist.html  ${global_dist}
    """

    stub:
    """
    touch ${sample_id}.dist.html
    """

}


process infer_sex {
    tag "${sample_id}"
    container "indapa/mosdepth-sex:latest"
    publishDir path: { "${params.mosdepth_output_dir}/${sample_id}" }, mode: 'copy', overwrite: true

    input:
    record(
        sample_id: String,
        summary: Path
    )

    output:
    record(
        sample_id: sample_id,
        sex_csv: file("${sample_id}_inferred_sex.csv"),
        mean_depth: file("${sample_id}_mean_depth.txt", optional: true)
    )

    script:
    """
    python3 /opt/bin/infer-sex.py --summary ${summary} --sample_id ${sample_id}
    """

    stub:
    """
    echo "sample_id,norm_x,norm_y,inferred_sex" > ${sample_id}_inferred_sex.csv
    echo "HG003,0.54,0.38,MALE" >> ${sample_id}_inferred_sex.csv
    touch ${sample_id}_mean_depth.txt
    """
}
