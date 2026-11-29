nextflow.enable.types = true

process glnexus_trio_by_chrom {
    tag "${family_id}_${chrom}"

    container "quay.io/mlin/glnexus:v1.2.7"

    input:
    record(
        family_id: String,
        chrom: String,
        child_gvcf: Path, child_tbi: Path,
        p1_gvcf: Path,    p1_tbi: Path,
        p2_gvcf: Path,    p2_tbi: Path
    )
    glnexus_bed: Path

    output:
    record(
        family_id: family_id,
        chrom: chrom,
        vcf: file("${family_id}.${chrom}.joint.vcf.gz"),
        vcf_tbi: file("${family_id}.${chrom}.joint.vcf.gz.tbi")
    )

    topic:
    tuple(task.process, 'glnexus', eval('glnexus_cli --help 2>&1 | grep -oE "release v[0-9]+[.][0-9]+([.][0-9]+)?" | head -1 | sed "s/release v//"')) >> 'versions'

    script:
    def avail_mem = (task.memory.toGiga() * 85).intdiv(100)  // 85% of task memory, in whole GB
    """
    set -euo pipefail

    # 1. Filter BED to target chromosome (escaped \$1 for Nextflow string interpolation)
    awk -v c="${chrom}" '\$1 == c' ${glnexus_bed} > region.bed

    # 2. Run GLnexus directly to binary BCF with explicit memory allocation
    glnexus_cli \
        --config DeepVariant_unfiltered \
        --threads ${task.cpus} \
        --mem-gbytes ${avail_mem} \
        --dir "GLnexus_${chrom}.DB" \
        --bed region.bed \
        ${child_gvcf} \
        ${p1_gvcf} \
        ${p2_gvcf} \
        > ${family_id}.${chrom}.joint.bcf

    # 3. Separate conversion step: BCF -> bgzipped VCF
    bcftools view \
        --threads ${task.cpus} \
        -Oz \
        -o ${family_id}.${chrom}.joint.vcf.gz \
        ${family_id}.${chrom}.joint.bcf

    # 4. Separate indexing step
    bcftools index -t --threads ${task.cpus} ${family_id}.${chrom}.joint.vcf.gz

    # 5. Cleanup temporary RocksDB directory and uncompressed BCF
    rm -rf "GLnexus_${chrom}.DB" "${family_id}.${chrom}.joint.bcf" region.bed
    """

    stub:
    """
    touch ${family_id}.${chrom}.joint.vcf.gz
    touch ${family_id}.${chrom}.joint.vcf.gz.tbi
    """
}

process concat_glnexus_vcf {
    tag "${family_id}"
    publishDir path: { "${params.glnexus_output_dir}/${family_id}" }, mode: 'copy', overwrite: true

    container "quay.io/biocontainers/bcftools:1.21--h8b25389_0"

    input:
    record(
        family_id: String,
        vcfs: List<Path>,
        tbis: List<Path>
    )

    output:
    record(
        family_id: family_id,
        vcf: file("${family_id}.joint.vcf.gz"),
        vcf_tbi: file("${family_id}.joint.vcf.gz.tbi")
    )

    topic:
    tuple(task.process, 'bcftools', eval('bcftools --version 2>&1 | grep -oE "[0-9]+[.][0-9]+([.][0-9]+)?" | head -1')) >> 'versions'

    script:
    """
    bcftools concat \
        --allow-overlaps \
        --output-type z \
        --output ${family_id}.joint.vcf.gz \
        ${vcfs.join(' ')}

    tabix -p vcf ${family_id}.joint.vcf.gz
    """

    stub:
    """
    touch ${family_id}.joint.vcf.gz
    touch ${family_id}.joint.vcf.gz.tbi
    """
}
