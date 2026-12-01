nextflow.enable.types = true

process whatshap_trio_phase {
    tag "${family_id}"
    publishDir path: { "${params.deepvariant_output_dir}/DV_trio/${family_id}" }, mode: 'copy', overwrite: true
    container "indapa/whatshap-tabix"

    input:
    // 1. Reference Files
    reference: Path
    reference_index: Path

    // 2. The joint-called VCF together with the trio BAMs
    record(
        family_id: String,
        vcf: Path, vcf_tbi: Path,
        child_id: String, child_bam: Path, child_bai: Path,
        p1_id: String,    p1_bam: Path,    p1_bai: Path,
        p2_id: String,    p2_bam: Path,    p2_bai: Path
    )

    output:
    record(
        family_id: family_id,
        child_id: child_id,
        phased_vcf: file("${family_id}.trio_phased.vcf.gz"),
        haplotagged_bam: file("${child_id}.haplotagged.bam"),
        ped_file: file("${family_id}.ped"),
        block_stats: file("${family_id}.blocks.tsv"),
        block_gtf: file("${family_id}.gtf")
    )

    topic:
    tuple(task.process, 'whatshap', eval('whatshap --version 2>&1 | grep -oE "[0-9]+[.][0-9]+([.][0-9]+)?" | head -1')) >> 'versions'

    script:
    """
    # 1. Create PED file

    echo "${family_id} ${child_id} ${p1_id} ${p2_id} 0 0" >> ${family_id}.ped

    # 2. Run Whatshap Phase
    whatshap phase \
        --ped ${family_id}.ped \
        --reference ${reference} \
        --output ${family_id}.trio_phased.vcf.gz \
        ${vcf} \
        ${child_bam} ${p1_bam} ${p2_bam}

    # 3. Index

    whatshap stats \
        --block-list=${family_id}.blocks.tsv \
        ${family_id}.trio_phased.vcf.gz


    # GTF
    whatshap stats --gtf=${family_id}.gtf ${family_id}.trio_phased.vcf.gz

    #haplotag
    tabix -p vcf ${family_id}.trio_phased.vcf.gz
    whatshap haplotag -o ${child_id}.haplotagged.bam --reference ${reference} ${family_id}.trio_phased.vcf.gz ${child_bam}
    """

    stub:
    """
    touch ${family_id}.trio_phased.vcf.gz
    touch ${family_id}.trio_phased.vcf.gz.tbi
    touch ${child_id}.haplotagged.bam
    touch ${child_id}.haplotagged.bam.bai
    touch ${family_id}.ped
    touch ${family_id}.blocks.tsv
    touch ${family_id}.gtf
    """
}


process WHATSHAP_PHASE_CHROM {
    tag "${family_id}:${chrom}"
    label 'process_medium'
    container "community.wave.seqera.io/library/bcftools_whatshap:16f1800bbb322710"

    input:
    record(
        family_id: String,
        chrom: String,
        vcf: Path, vcf_tbi: Path,
        child_id: String, child_bam: Path, child_bai: Path,
        p1_id: String,    p1_bam: Path,    p1_bai: Path,
        p2_id: String,    p2_bam: Path,    p2_bai: Path
    )
    reference: Path
    reference_index: Path

    output:
    record(
        family_id: family_id,
        chrom: chrom,
        phased_vcf: file("${family_id}.${chrom}.phased.vcf.gz"),
        phased_vcf_tbi: file("${family_id}.${chrom}.phased.vcf.gz.tbi")
    )

    topic:
    tuple(task.process, 'whatshap', eval('whatshap --version 2>&1 | grep -oE "[0-9]+[.][0-9]+([.][0-9]+)?" | head -1')) >> 'versions'

    script:
    """
    echo "${family_id} ${child_id} ${p1_id} ${p2_id} 0 0" > ${family_id}.ped

    whatshap phase \
        --ped ${family_id}.ped \
        --reference ${reference} \
        --chromosome ${chrom} \
        --output ${family_id}.${chrom}.phased.tmp.vcf.gz \
        ${vcf} \
        ${child_bam} ${p1_bam} ${p2_bam}
    tabix -p vcf ${family_id}.${chrom}.phased.tmp.vcf.gz

    # keep only this chromosome's (now phased) records
    bcftools view -r ${chrom} -Oz -o ${family_id}.${chrom}.phased.vcf.gz ${family_id}.${chrom}.phased.tmp.vcf.gz
    tabix -p vcf ${family_id}.${chrom}.phased.vcf.gz
    """


    stub:
    """
    touch ${family_id}.${chrom}.phased.vcf.gz
    touch ${family_id}.${chrom}.phased.vcf.gz.tbi
    """
}

process CONCAT_PHASED_VCFS {
    tag "${family_id}"
    label 'process_low'
    container "quay.io/biocontainers/bcftools:1.17--haef29d1_0"
    publishDir path: { "${params.whatshap_output_dir}/${family_id}" }, mode: 'copy', overwrite: true

    input:
    record(
        family_id: String,
        phased_vcfs: List<Path>,
        phased_vcfs_tbi: List<Path>
    )

    output:
    record(
        family_id: family_id,
        phased_vcf: file("${family_id}.trio_phased.vcf.gz"),
        phased_vcf_tbi: file("${family_id}.trio_phased.vcf.gz.tbi")
    )

    topic:
    tuple(task.process, 'bcftools', eval('bcftools --version 2>&1 | grep -oE "[0-9]+[.][0-9]+([.][0-9]+)?" | head -1')) >> 'versions'

    script:
    """
    ls *.phased.vcf.gz | sort -V > vcf_list.txt
    bcftools concat --file-list vcf_list.txt -Oz -o ${family_id}.trio_phased.vcf.gz
    bcftools index -t ${family_id}.trio_phased.vcf.gz
    """

    stub:
    """
    touch ${family_id}.trio_phased.vcf.gz
    touch ${family_id}.trio_phased.vcf.gz.tbi
    """
}

process SPLIT_TRIO_VCF_BY_SAMPLE {
    tag "${family_id}"
    label 'process_low'
    container "quay.io/biocontainers/bcftools:1.17--haef29d1_0"

    input:
    record(
        family_id: String,
        vcf: Path, vcf_tbi: Path,
        child_id: String, p1_id: String, p2_id: String
    )

    output:
    record(
        family_id: family_id,
        child_id: child_id, child_vcf: file("${child_id}.vcf.gz"),
        p1_id: p1_id,       p1_vcf: file("${p1_id}.vcf.gz"),
        p2_id: p2_id,       p2_vcf: file("${p2_id}.vcf.gz")
    )

    topic:
    tuple(task.process, 'bcftools', eval('bcftools --version 2>&1 | grep -oE "[0-9]+[.][0-9]+([.][0-9]+)?" | head -1')) >> 'versions'

    script:
    """
    bcftools view -s ${child_id} --min-ac=1 -a -Oz -o ${child_id}.vcf.gz ${vcf}
    bcftools view -s ${p1_id}    --min-ac=1 -a -Oz -o ${p1_id}.vcf.gz    ${vcf}
    bcftools view -s ${p2_id}    --min-ac=1 -a -Oz -o ${p2_id}.vcf.gz    ${vcf}
    """

    stub:
    """
    touch ${child_id}.vcf.gz
    touch ${p1_id}.vcf.gz
    touch ${p2_id}.vcf.gz
    """
}

process WHATSHAP_STATS_HAPLOTAG {
    tag "${family_id}"
    label 'process_medium'
    publishDir path: { "${params.whatshap_output_dir}/${family_id}" }, mode: 'copy', overwrite: true
    container "indapa/whatshap-tabix"

    input:
    record(
        family_id: String,
        vcf: Path, vcf_tbi: Path,
        child_id: String, child_bam: Path, child_bai: Path,
        p1_id: String, p2_id: String
    )
    reference: Path
    reference_index: Path

    output:
    record(
        family_id: family_id,
        child_id: child_id,
        haplotagged_bam: file("${child_id}.haplotagged.bam"),
        ped_file: file("${family_id}.ped"),
        block_stats: file("${family_id}.blocks.tsv"),
        block_gtf: file("${family_id}.gtf")
    )

    topic:
    tuple(task.process, 'whatshap', eval('whatshap --version 2>&1 | grep -oE "[0-9]+[.][0-9]+([.][0-9]+)?" | head -1')) >> 'versions'

    script:
    """
    echo "${family_id} ${child_id} ${p1_id} ${p2_id} 0 0" > ${family_id}.ped

    whatshap stats \
        --block-list=${family_id}.blocks.tsv \
        ${vcf}

    whatshap stats --gtf=${family_id}.gtf ${vcf}

    whatshap haplotag \
        -o ${child_id}.haplotagged.bam \
        --reference ${reference} \
        ${vcf} ${child_bam}
    """

    stub:
    """
    touch ${family_id}.trio_phased.vcf.gz
    touch ${child_id}.haplotagged.bam
    touch ${family_id}.ped
    touch ${family_id}.blocks.tsv
    touch ${family_id}.gtf
    """
}
