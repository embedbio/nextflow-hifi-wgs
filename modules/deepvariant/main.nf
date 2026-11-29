nextflow.enable.types = true

process bcftools_deepvariant_norm {
    label 'process_medium'
    tag "${sample_id}"
    publishDir path: { "${params.deepvariant_output_dir}/${sample_id}" }, mode: 'copy', overwrite: true

    container "quay.io/biocontainers/bcftools:1.17--haef29d1_0"

    input:
    ref: Path  // Reference genome
    record(    // VCF from DeepVariant
        sample_id: String,
        vcf: Path,
        vcf_tbi: Path
    )

    output:
    record(
        sample_id: sample_id,
        vcf: file("${sample_id}.deepvariant.normalized.vcf.gz"),
        vcf_tbi: file("${sample_id}.deepvariant.normalized.vcf.gz.tbi")
    )

    topic:
    tuple(task.process, 'bcftools', eval('bcftools --version 2>&1 | grep -oE "[0-9]+[.][0-9]+([.][0-9]+)?" | head -1')) >> 'versions'

    script:
    """
    bcftools norm \\
        -f ${ref} \\
        -m -both \\
        -O z \\
        -o ${sample_id}.deepvariant.normalized.vcf.gz \\
        ${vcf}

    bcftools index -t ${sample_id}.deepvariant.normalized.vcf.gz
    """

    stub:
    """
    touch ${sample_id}.deepvariant.normalized.vcf.gz
    touch ${sample_id}.deepvariant.normalized.vcf.gz.tbi
    """
}


process deepvariant_targeted_region {
    label 'high_memory'
    tag "${sample_id}"
    publishDir path: { "${params.deepvariant_output_dir}/${sample_id}" }, mode: 'copy', overwrite: true

    container "google/deepvariant:1.8.0"

    input:
    ref: Path        // Reference genome
    ref_index: Path  // reference index
    record(          // Input BAM file
        sample_id: String,
        bam: Path,
        bai: Path
    )
    threads: Integer                // Number of shards/threads
    target_region_string: String?   // Target e.g. chr20:1000000-2000000


    output:
    record(
        sample_id: sample_id,
        vcf: file("${sample_id}.deepvariant.vcf.gz"),
        vcf_tbi: file("${sample_id}.deepvariant.vcf.gz.tbi"),
        gvcf: file("${sample_id}.deepvariant.g.vcf.gz"),
        gvcf_tbi: file("${sample_id}.deepvariant.g.vcf.gz.tbi")
    )

    topic:
    tuple(task.process, 'deepvariant', eval('/opt/deepvariant/bin/run_deepvariant --version 2>/dev/null | grep -oE "[0-9]+[.][0-9]+([.][0-9]+)?" | head -1')) >> 'versions'

    script:
    def regions_flag = target_region_string ? "--regions \"${target_region_string}\"" : ""
    """
    /opt/deepvariant/bin/run_deepvariant \
        --model_type PACBIO \
        --ref ${ref} \
        --reads ${bam} \
        --output_vcf ${sample_id}.deepvariant.vcf.gz \
        --output_gvcf ${sample_id}.deepvariant.g.vcf.gz \
        --num_shards ${threads} \
        ${regions_flag}

    """

    stub:
    """
    touch ${sample_id}.deepvariant.vcf.gz
    touch ${sample_id}.deepvariant.vcf.gz.tbi
    touch ${sample_id}.deepvariant.g.vcf.gz
    touch ${sample_id}.deepvariant.g.vcf.gz.tbi
    """

}

process deeptrio_wgs {
    tag "${family_id}"
    publishDir path: { "${params.deepvariant_output_dir}/DV_trio/${family_id}" }, mode: 'copy', overwrite: true

    // DeepTrio is included in the standard DeepVariant container
    container "google/deepvariant:deeptrio-1.10.0"

    input:
    ref: Path        // Reference genome
    ref_index: Path  // Reference index

    // Family ID + (ID, BAM, BAI) for Child, Parent1, Parent2
    record(
        family_id: String,
        child_id: String, child_bam: Path, child_bai: Path,
        p1_id: String,    p1_bam: Path,    p1_bai: Path,
        p2_id: String,    p2_bam: Path,    p2_bai: Path
    )



    output:
    record(
        family_id: family_id,
        child_id: child_id,
        child_vcf: file("${child_id}.vcf.gz"),   child_vcf_tbi: file("${child_id}.vcf.gz.tbi"),
        child_gvcf: file("${child_id}.g.vcf.gz"), child_gvcf_tbi: file("${child_id}.g.vcf.gz.tbi"),
        p1_id: p1_id,
        p1_vcf: file("${p1_id}.vcf.gz"),         p1_vcf_tbi: file("${p1_id}.vcf.gz.tbi"),
        p1_gvcf: file("${p1_id}.g.vcf.gz"),       p1_gvcf_tbi: file("${p1_id}.g.vcf.gz.tbi"),
        p2_id: p2_id,
        p2_vcf: file("${p2_id}.vcf.gz"),         p2_vcf_tbi: file("${p2_id}.vcf.gz.tbi"),
        p2_gvcf: file("${p2_id}.g.vcf.gz"),       p2_gvcf_tbi: file("${p2_id}.g.vcf.gz.tbi")
    )

    topic:
    tuple(task.process, 'deeptrio', eval('/opt/deepvariant/bin/deeptrio/run_deeptrio --version 2>/dev/null | grep -oE "[0-9]+[.][0-9]+([.][0-9]+)?" | head -1')) >> 'versions'

    script:

    """

    /opt/deepvariant/bin/deeptrio/run_deeptrio \
        --model_type PACBIO \
        --ref ${ref} \
        --reads_child ${child_bam} \
        --reads_parent1 ${p1_bam} \
        --reads_parent2 ${p2_bam} \
        --sample_name_child "${child_id}" \
        --sample_name_parent1 "${p1_id}" \
        --sample_name_parent2 "${p2_id}" \
        --output_vcf_child ${child_id}.vcf.gz \
        --output_vcf_parent1 ${p1_id}.vcf.gz \
        --output_vcf_parent2 ${p2_id}.vcf.gz \
        --output_gvcf_child ${child_id}.g.vcf.gz \
        --output_gvcf_parent1 ${p1_id}.g.vcf.gz \
        --output_gvcf_parent2 ${p2_id}.g.vcf.gz \
        --num_shards ${task.cpus}

    """

    stub:
    """
    touch ${child_id}.vcf.gz ${child_id}.vcf.gz.tbi ${child_id}.g.vcf.gz ${child_id}.g.vcf.gz.tbi
    touch ${p1_id}.vcf.gz ${p1_id}.vcf.gz.tbi ${p1_id}.g.vcf.gz ${p1_id}.g.vcf.gz.tbi
    touch ${p2_id}.vcf.gz ${p2_id}.vcf.gz.tbi ${p2_id}.g.vcf.gz ${p2_id}.g.vcf.gz.tbi
    """
}

process deeptrio_wgs_by_chrom {
    tag "${family_id}_${interval_bed.baseName}"
    //publishDir path: { "${params.deepvariant_output_dir}/DV_trio/${family_id}/by_chrom" }, mode: 'copy', overwrite: true
    container "google/deepvariant:deeptrio-1.10.0"

    stageInMode 'copy' // avoid virtual file pointers with deep variant

    input:
    ref: Path
    ref_index: Path
    record(
        family_id: String,
        child_id: String, child_bam: Path, child_bai: Path,
        p1_id: String,    p1_bam: Path,    p1_bai: Path,
        p2_id: String,    p2_bam: Path,    p2_bai: Path,
        interval_bed: Path  // Targeted region for this chunk
    )

    output:
    record(
        family_id: family_id,
        interval: interval_bed.baseName,
        child_id: child_id,
        child_vcf: file("${child_id}.${interval_bed.baseName}.vcf.gz"),   child_vcf_tbi: file("${child_id}.${interval_bed.baseName}.vcf.gz.tbi"),
        child_gvcf: file("${child_id}.${interval_bed.baseName}.g.vcf.gz"), child_gvcf_tbi: file("${child_id}.${interval_bed.baseName}.g.vcf.gz.tbi"),
        p1_id: p1_id,
        p1_vcf: file("${p1_id}.${interval_bed.baseName}.vcf.gz"),         p1_vcf_tbi: file("${p1_id}.${interval_bed.baseName}.vcf.gz.tbi"),
        p1_gvcf: file("${p1_id}.${interval_bed.baseName}.g.vcf.gz"),       p1_gvcf_tbi: file("${p1_id}.${interval_bed.baseName}.g.vcf.gz.tbi"),
        p2_id: p2_id,
        p2_vcf: file("${p2_id}.${interval_bed.baseName}.vcf.gz"),         p2_vcf_tbi: file("${p2_id}.${interval_bed.baseName}.vcf.gz.tbi"),
        p2_gvcf: file("${p2_id}.${interval_bed.baseName}.g.vcf.gz"),       p2_gvcf_tbi: file("${p2_id}.${interval_bed.baseName}.g.vcf.gz.tbi")
    )

    topic:
    tuple(task.process, 'deeptrio', eval('/opt/deepvariant/bin/deeptrio/run_deeptrio --version 2>/dev/null | grep -oE "[0-9]+[.][0-9]+([.][0-9]+)?" | head -1')) >> 'versions'

    script:
    def model_type = task.ext.model_type ?: 'PACBIO'
    """
    mkdir -p /tmp_local/deeptrio_${family_id}_${interval_bed.baseName}

    # 2. Direct Bazel, Python, and system temp files to local instance storage
    export TMPDIR=/tmp_local/deeptrio_${family_id}_${interval_bed.baseName}
    export HOME=/tmp_local/deeptrio_${family_id}_${interval_bed.baseName}
    export PYTHON_RUNFILES_DIRECTORY=/tmp_local/deeptrio_${family_id}_${interval_bed.baseName}

    # 3. Prewarm Bazel runfiles locally
    /opt/deepvariant/bin/deeptrio/make_examples --help > /dev/null 2>&1 || true

    # 4. Run DeepTrio, explicitly telling it to write intermediate TFRecords to local disk
    /opt/deepvariant/bin/deeptrio/run_deeptrio \
        --model_type ${model_type} \
        --ref ${ref} \
        --reads_child ${child_bam} \
        --reads_parent1 ${p1_bam} \
        --reads_parent2 ${p2_bam} \
        --sample_name_child "${child_id}" \
        --sample_name_parent1 "${p1_id}" \
        --sample_name_parent2 "${p2_id}" \
        --output_vcf_child ${child_id}.${interval_bed.baseName}.vcf.gz \
        --output_vcf_parent1 ${p1_id}.${interval_bed.baseName}.vcf.gz \
        --output_vcf_parent2 ${p2_id}.${interval_bed.baseName}.vcf.gz \
        --output_gvcf_child ${child_id}.${interval_bed.baseName}.g.vcf.gz \
        --output_gvcf_parent1 ${p1_id}.${interval_bed.baseName}.g.vcf.gz \
        --output_gvcf_parent2 ${p2_id}.${interval_bed.baseName}.g.vcf.gz \
        --num_shards ${task.cpus} \
        --regions ${interval_bed} \
        --intermediate_results_dir /tmp_local/deeptrio_${family_id}_${interval_bed.baseName}/intermediate \
        --call_variants_extra_args="allow_empty_examples=true"

    # 5. Clean up local disk space upon completion
    rm -rf /tmp_local/deeptrio_${family_id}_${interval_bed.baseName}
    """

    stub:
    """
    touch ${child_id}.${interval_bed.baseName}.vcf.gz ${child_id}.${interval_bed.baseName}.vcf.gz.tbi ${child_id}.${interval_bed.baseName}.g.vcf.gz ${child_id}.${interval_bed.baseName}.g.vcf.gz.tbi
    touch ${p1_id}.${interval_bed.baseName}.vcf.gz ${p1_id}.${interval_bed.baseName}.vcf.gz.tbi ${p1_id}.${interval_bed.baseName}.g.vcf.gz ${p1_id}.${interval_bed.baseName}.g.vcf.gz.tbi
    touch ${p2_id}.${interval_bed.baseName}.vcf.gz ${p2_id}.${interval_bed.baseName}.vcf.gz.tbi ${p2_id}.${interval_bed.baseName}.g.vcf.gz ${p2_id}.${interval_bed.baseName}.g.vcf.gz.tbi
    """
}


process deeptrio_wgs_50mb_chunk {
    tag "${family_id}_${interval_bed.baseName}"
    container "google/deepvariant:deeptrio-1.10.0"

    stageInMode 'copy'

    cpus 16
    memory 32.GB
    accelerator 1
    containerOptions '--gpus all'

    input:
    ref: Path
    ref_index: Path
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
        interval: interval_bed.baseName,
        child_id: child_id,
        child_vcf: file("${child_id}.${interval_bed.baseName}.vcf.gz"),   child_vcf_tbi: file("${child_id}.${interval_bed.baseName}.vcf.gz.tbi"),
        child_gvcf: file("${child_id}.${interval_bed.baseName}.g.vcf.gz"), child_gvcf_tbi: file("${child_id}.${interval_bed.baseName}.g.vcf.gz.tbi"),
        p1_id: p1_id,
        p1_vcf: file("${p1_id}.${interval_bed.baseName}.vcf.gz"),         p1_vcf_tbi: file("${p1_id}.${interval_bed.baseName}.vcf.gz.tbi"),
        p1_gvcf: file("${p1_id}.${interval_bed.baseName}.g.vcf.gz"),       p1_gvcf_tbi: file("${p1_id}.${interval_bed.baseName}.g.vcf.gz.tbi"),
        p2_id: p2_id,
        p2_vcf: file("${p2_id}.${interval_bed.baseName}.vcf.gz"),         p2_vcf_tbi: file("${p2_id}.${interval_bed.baseName}.vcf.gz.tbi"),
        p2_gvcf: file("${p2_id}.${interval_bed.baseName}.g.vcf.gz"),       p2_gvcf_tbi: file("${p2_id}.${interval_bed.baseName}.g.vcf.gz.tbi")
    )

    topic:
    tuple(task.process, 'deeptrio', eval('/opt/deepvariant/bin/deeptrio/run_deeptrio --version 2>/dev/null | grep -oE "[0-9]+[.][0-9]+([.][0-9]+)?" | head -1')) >> 'versions'

    script:
    def model_type = task.ext.model_type ?: 'PACBIO'
    """
    # Enforce BAM index locality
    [ -f "${child_bam}.bai" ] || ln -s ${child_bai} ${child_bam}.bai
    [ -f "${p1_bam}.bai" ]    || ln -s ${p1_bai}    ${p1_bam}.bai
    [ -f "${p2_bam}.bai" ]    || ln -s ${p2_bai}    ${p2_bam}.bai

    mkdir -p /tmp_local/deeptrio_${family_id}_${interval_bed.baseName}

    export TMPDIR=/tmp_local/deeptrio_${family_id}_${interval_bed.baseName}
    export HOME=/tmp_local/deeptrio_${family_id}_${interval_bed.baseName}
    export PYTHON_RUNFILES_DIRECTORY=/tmp_local/deeptrio_${family_id}_${interval_bed.baseName}

    /opt/deepvariant/bin/deeptrio/make_examples --help > /dev/null 2>&1 || true

    /opt/deepvariant/bin/deeptrio/run_deeptrio \\
        --model_type ${model_type} \\
        --ref ${ref} \\
        --reads_child ${child_bam} \\
        --reads_parent1 ${p1_bam} \\
        --reads_parent2 ${p2_bam} \\
        --sample_name_child "${child_id}" \\
        --sample_name_parent1 "${p1_id}" \\
        --sample_name_parent2 "${p2_id}" \\
        --output_vcf_child ${child_id}.${interval_bed.baseName}.vcf.gz \\
        --output_vcf_parent1 ${p1_id}.${interval_bed.baseName}.vcf.gz \\
        --output_vcf_parent2 ${p2_id}.${interval_bed.baseName}.vcf.gz \\
        --output_gvcf_child ${child_id}.${interval_bed.baseName}.g.vcf.gz \\
        --output_gvcf_parent1 ${p1_id}.${interval_bed.baseName}.g.vcf.gz \\
        --output_gvcf_parent2 ${p2_id}.${interval_bed.baseName}.g.vcf.gz \\
        --num_shards ${task.cpus} \\
        --regions ${interval_bed} \\
        --intermediate_results_dir /tmp_local/deeptrio_${family_id}_${interval_bed.baseName}/intermediate \\
        --call_variants_extra_args="allow_empty_examples=true"

    rm -rf /tmp_local/deeptrio_${family_id}_${interval_bed.baseName}
    """

    stub:
    """
    touch ${child_id}.${interval_bed.baseName}.vcf.gz ${child_id}.${interval_bed.baseName}.vcf.gz.tbi ${child_id}.${interval_bed.baseName}.g.vcf.gz ${child_id}.${interval_bed.baseName}.g.vcf.gz.tbi
    touch ${p1_id}.${interval_bed.baseName}.vcf.gz ${p1_id}.${interval_bed.baseName}.vcf.gz.tbi ${p1_id}.${interval_bed.baseName}.g.vcf.gz ${p1_id}.${interval_bed.baseName}.g.vcf.gz.tbi
    touch ${p2_id}.${interval_bed.baseName}.vcf.gz ${p2_id}.${interval_bed.baseName}.vcf.gz.tbi ${p2_id}.${interval_bed.baseName}.g.vcf.gz ${p2_id}.${interval_bed.baseName}.g.vcf.gz.tbi
    """
}


process concat_chrom_chunks_vcf {
    tag "${family_id} - ${sample_id} - ${chrom} (${file_type})"
    publishDir path: { "${params.deepvariant_output_dir}/DV_trio/${family_id}/by_chrom/${chrom}" }, mode: 'copy', overwrite: true

    container "community.wave.seqera.io/library/bcftools:1.21--4335bec1d7b44d11"

    input:
    record(
        family_id: String,
        sample_id: String,
        chrom: String,
        file_type: String,  // "vcf.gz" or "g.vcf.gz"
        chunk_files: List<Path>,
        chunk_indices: List<Path>
    )

    output:
    record(
        family_id: family_id,
        sample_id: sample_id,
        chrom: chrom,
        file_type: file_type,
        vcf: file("${sample_id}.${chrom}.merged.${file_type}"),
        vcf_tbi: file("${sample_id}.${chrom}.merged.${file_type}.tbi")
    )

    topic:
    tuple(task.process, 'bcftools', eval('bcftools --version 2>&1 | grep -oE "[0-9]+[.][0-9]+([.][0-9]+)?" | head -1')) >> 'versions'

    script:
    def out_file = "${sample_id}.${chrom}.merged.${file_type}"

    // 1. Sort files natively in Groovy to guarantee genomic order
    def sorted_chunks = chunk_files.toSorted { a, b -> a.name <=> b.name }
    """
    rm -f clean_file_list.txt
    echo "${sample_id}" > correct_sample.txt
    mkdir -p sanitized/

    # 1. Loop through the exact array Nextflow gave us, completely ignoring file extensions
    for f in ${sorted_chunks.join(' ')}; do
        bcftools reheader -s correct_sample.txt "\$f" -o sanitized/"\$f"
        bcftools index -t sanitized/"\$f"
    done

    # 2. Re-read the exact same sorted array names out of the sanitized directory
    # to guarantee they stay in genomic order without using standard ls wildcards
    for f in ${sorted_chunks.join(' ')}; do
        echo "sanitized/\$f" >> clean_file_list.txt
    done

    # 3. Concatenate and index safely
    bcftools concat -a -f clean_file_list.txt -O z -o ${out_file}
    bcftools index -t ${out_file}
    """

    stub:
    """
    touch ${sample_id}.${chrom}.merged.${file_type}
    touch ${sample_id}.${chrom}.merged.${file_type}.tbi
    """
}

process concat_wgs_vcf {
    tag "${sample_id} Final WGS (${file_type})"
    publishDir path: { "${params.deepvariant_output_dir}/DV_trio/${family_id}" }, mode: 'copy', overwrite: true

    container "community.wave.seqera.io/library/bcftools:1.21--4335bec1d7b44d11"

    input:
    record(
        family_id: String,
        sample_id: String,
        file_type: String,  // "vcf.gz" or "g.vcf.gz"
        chrom_files: List<Path>,
        tbis: List<Path>
    )

    output:
    record(
        family_id: family_id,
        sample_id: sample_id,
        file_type: file_type,
        vcf: file("${sample_id}.${file_type}"),
        vcf_tbi: file("${sample_id}.${file_type}.tbi")
    )

    topic:
    tuple(task.process, 'bcftools', eval('bcftools --version 2>&1 | grep -oE "[0-9]+[.][0-9]+([.][0-9]+)?" | head -1')) >> 'versions'

    script:
    // 1. Staged filenames, e.g. "HG003.chr15.merged.g.vcf.gz"
    def staged_names = chrom_files.collect { f -> f.name }

    // 2. Define the desired order of chromosomes
    def chrom_order = (1..22).collect { num -> "chr${num}" }.toList() + ['chrX', 'chrY']

    // 3. Build a list of files that exist in our input, ordered by chromosome
    def ordered_files = chrom_order
        .collect { chrom ->
            staged_names.find { name -> name.contains(".${chrom}.") && name.endsWith(".${file_type}") }
        }
        .findAll { name -> name != null }
    """
    rm -f wgs_list.txt

    # Write the perfectly ordered staged filenames straight to the file list
    ${ordered_files.collect { name -> "echo '$name' >> wgs_list.txt" }.join('\n')}
    # Safe to use --naive here because whole chromosomes do not overlap coordinates
    bcftools concat \
        --naive \
        -f wgs_list.txt \
        -O z \
        -o ${sample_id}.${file_type}

    bcftools index -t ${sample_id}.${file_type}
    """

    stub:
    """
    touch ${sample_id}.${file_type}
    touch ${sample_id}.${file_type}.tbi
    """
}


process concat_chrom_chunks_vcf_singleton {
    tag "${sample_id} - ${chrom} (${file_type})"
    publishDir path: { "${params.deepvariant_output_dir}/singletons/${sample_id}/by_chrom" }, mode: 'copy', overwrite: true

    container "community.wave.seqera.io/library/bcftools:1.21--4335bec1d7b44d11"

    input:
    record(
        sample_id: String,
        chrom: String,
        file_type: String,  // "vcf.gz" or "g.vcf.gz"
        chunk_files: List<Path>,
        chunk_indices: List<Path>
    )

    output:
    record(
        sample_id: sample_id,
        chrom: chrom,
        file_type: file_type,
        vcf: file("${sample_id}.${chrom}.merged.${file_type}"),
        vcf_tbi: file("${sample_id}.${chrom}.merged.${file_type}.tbi")
    )

    topic:
    tuple(task.process, 'bcftools', eval('bcftools --version 2>&1 | grep -oE "[0-9]+[.][0-9]+([.][0-9]+)?" | head -1')) >> 'versions'

    script:
    def out_file  = "${sample_id}.${chrom}.merged.${file_type}"

    // Sort chunk files in Groovy using natural alphanumeric version sort
    def sorted_chunks = chunk_files.toSorted { a, b ->
        a.name.tokenize('.').first() <=> b.name.tokenize('.').first()
    }
    """
    rm -f clean_file_list.txt
    echo "${sample_id}" > correct_sample.txt
    mkdir -p sanitized/

    # 1. Reheader files to guarantee single-sample header uniformity
    for f in ${sorted_chunks.join(' ')}; do
        bcftools reheader -s correct_sample.txt "\$f" -o sanitized/"\$f"
        bcftools index -t sanitized/"\$f"
    done

    # 2. Build explicit file list in guaranteed genomic coordinate order
    for f in ${sorted_chunks.join(' ')}; do
        echo "sanitized/\$f" >> clean_file_list.txt
    done

    # 3. Concatenate shards along the chromosome and index
    bcftools concat -a -f clean_file_list.txt -O z -o ${out_file}
    bcftools index -t ${out_file}
    """

    stub:
    """
    touch ${sample_id}.${chrom}.merged.${file_type}
    touch ${sample_id}.${chrom}.merged.${file_type}.tbi
    """
}


process concat_full_genome_vcf_singleton {
    tag "${sample_id} (${file_type})"
    publishDir path: { "${params.deepvariant_output_dir}/singletons/${sample_id}" }, mode: 'copy', overwrite: true

    container "community.wave.seqera.io/library/bcftools:1.21--4335bec1d7b44d11"

    input:
    record(
        sample_id: String,
        file_type: String,  // "vcf.gz" or "g.vcf.gz"
        chrom_vcfs: List<Path>,
        chrom_tbis: List<Path>
    )

    output:
    record(
        sample_id: sample_id,
        file_type: file_type,
        vcf: file("${sample_id}.deepvariant.${file_type}"),
        vcf_tbi: file("${sample_id}.deepvariant.${file_type}.tbi")
    )

    topic:
    tuple(task.process, 'bcftools', eval('bcftools --version 2>&1 | grep -oE "[0-9]+[.][0-9]+([.][0-9]+)?" | head -1')) >> 'versions'

    script:
    def out_file = "${sample_id}.deepvariant.${file_type}"
    """
    # Sort per-chromosome files into standard genomic order (chr1-22, X, Y)
    ls -1 *.${file_type} | sort -V > genome_file_list.txt

    # Concatenate all chromosomes into final genome-wide VCF/gVCF
    bcftools concat -a -f genome_file_list.txt -O z -o ${out_file}
    bcftools index -t ${out_file}
    """

    stub:
    """
    touch ${sample_id}.deepvariant.${file_type}
    touch ${sample_id}.deepvariant.${file_type}.tbi
    """
}

process deepvariant_wgs_parabricks {

    tag "${sample_id}"
    publishDir path: { "${params.deepvariant_output_dir}/${sample_id}" }, mode: 'copy', overwrite: true


    container "nvcr.io/nvidia/clara/clara-parabricks:4.7.1-1"

    // 2. Add GPU directives for Nextflow & Docker/Apptainer container runtime
    accelerator 1
    containerOptions '--gpus all'

    input:
    ref: Path        // Reference genome FASTA
    ref_index: Path  // Reference index (.fai)
    record(          // Aligned BAM + index
        sample_id: String,
        bam: Path,
        bai: Path
    )

    output:
    record(
        sample_id: sample_id,
        vcf: file("${sample_id}.deepvariant.vcf.gz"),
        vcf_tbi: file("${sample_id}.deepvariant.vcf.gz.tbi"),
        gvcf: file("${sample_id}.deepvariant.g.vcf.gz"),
        gvcf_tbi: file("${sample_id}.deepvariant.g.vcf.gz.tbi")
    )

    topic:
    tuple(task.process, 'parabricks', eval('pbrun version 2>&1 | grep -oE "[0-9]+[.][0-9]+([.][0-9]+)?" | head -1')) >> 'versions'

    script:
    def model_type = task.ext.model_type ?: 'pacbio'

    """
    pbrun deepvariant \\
        --ref ${ref} \\
        --in-bam ${bam} \\
        --out-variants ${sample_id}.deepvariant.vcf.gz \\
        --mode ${model_type} \\
        --gvcf \\
        --num-gpus 1
    """

    stub:
    """
    touch ${sample_id}.deepvariant.vcf.gz
    touch ${sample_id}.deepvariant.vcf.gz.tbi
    touch ${sample_id}.deepvariant.g.vcf.gz
    touch ${sample_id}.deepvariant.g.vcf.gz.tbi
    """
}

process deepvariant_wgs {

    tag "${sample_id}"
    publishDir path: { "${params.deepvariant_output_dir}/${sample_id}" }, mode: 'copy', overwrite: true

    container "google/deepvariant:1.10.0"

    input:
    ref: Path        // Reference genome FASTA
    ref_index: Path  // Reference index (.fai)
    record(          // Aligned BAM + index
        sample_id: String,
        bam: Path,
        bai: Path
    )

    output:
    record(
        sample_id: sample_id,
        vcf: file("${sample_id}.deepvariant.vcf.gz"),
        vcf_tbi: file("${sample_id}.deepvariant.vcf.gz.tbi"),
        gvcf: file("${sample_id}.deepvariant.g.vcf.gz"),
        gvcf_tbi: file("${sample_id}.deepvariant.g.vcf.gz.tbi")
    )

    topic:
    tuple(task.process, 'deepvariant', eval('/opt/deepvariant/bin/run_deepvariant --version 2>/dev/null | grep -oE "[0-9]+[.][0-9]+([.][0-9]+)?" | head -1')) >> 'versions'

    script:
    //def args = task.ext.args ?: ''
    def model_type = task.ext.model_type ?: 'PACBIO'

    """
    /opt/deepvariant/bin/run_deepvariant \\
        --model_type ${model_type} \\
        --ref ${ref} \\
        --reads ${bam} \\
        --output_vcf ${sample_id}.deepvariant.vcf.gz \\
        --output_gvcf ${sample_id}.deepvariant.g.vcf.gz \\
        --num_shards ${task.cpus}
    """

    stub:
    """
    touch ${sample_id}.deepvariant.vcf.gz
    touch ${sample_id}.deepvariant.vcf.gz.tbi
    touch ${sample_id}.deepvariant.g.vcf.gz
    touch ${sample_id}.deepvariant.g.vcf.gz.tbi
    """
}

process DEEPVARIANT_CHUNK {
    tag "${sample_id}_${interval_bed.baseName}"
    container "google/deepvariant:1.10.0"




    input:
    ref: Path
    ref_index: Path
    record(
        sample_id: String,
        bam: Path,
        bai: Path,
        interval_bed: Path  // 50MB chunk bed file e.g. chr1_0_50000000.bed
    )

    output:
    record(
        sample_id: sample_id,
        interval: interval_bed.baseName,
        vcf: file("${sample_id}.${interval_bed.baseName}.vcf.gz"),
        vcf_tbi: file("${sample_id}.${interval_bed.baseName}.vcf.gz.tbi"),
        gvcf: file("${sample_id}.${interval_bed.baseName}.g.vcf.gz"),
        gvcf_tbi: file("${sample_id}.${interval_bed.baseName}.g.vcf.gz.tbi")
    )

    topic:
    tuple(task.process, 'deepvariant', eval('/opt/deepvariant/bin/run_deepvariant --version 2>/dev/null | grep -oE "[0-9]+[.][0-9]+([.][0-9]+)?" | head -1')) >> 'versions'

    script:
    def model_type = task.ext.model_type ?: 'PACBIO'
    """
    mkdir -p /tmp_local/deepvariant_${sample_id}_${interval_bed.baseName}

    # 1. Direct Bazel, Python, and system temp files to local instance storage
    export TMPDIR=/tmp_local/deepvariant_${sample_id}_${interval_bed.baseName}
    export HOME=/tmp_local/deepvariant_${sample_id}_${interval_bed.baseName}
    export PYTHON_RUNFILES_DIRECTORY=/tmp_local/deepvariant_${sample_id}_${interval_bed.baseName}

    # 2. Prewarm Bazel runfiles locally
    /opt/deepvariant/bin/make_examples --help > /dev/null 2>&1 || true

    # 3. Run DeepVariant single sample over the 50MB chunk BED region
    /opt/deepvariant/bin/run_deepvariant \\
        --model_type ${model_type} \\
        --ref ${ref} \\
        --reads ${bam} \\
        --output_vcf ${sample_id}.${interval_bed.baseName}.vcf.gz \\
        --output_gvcf ${sample_id}.${interval_bed.baseName}.g.vcf.gz \\
        --num_shards ${task.cpus} \\
        --regions ${interval_bed} \\
        --intermediate_results_dir /tmp_local/deepvariant_${sample_id}_${interval_bed.baseName}/intermediate \\
        --call_variants_extra_args="allow_empty_examples=true"

    # 4. Clean up local disk space upon completion
    rm -rf /tmp_local/deepvariant_${sample_id}_${interval_bed.baseName}
    """

    stub:
    """
    touch ${sample_id}.${interval_bed.baseName}.vcf.gz ${sample_id}.${interval_bed.baseName}.vcf.gz.tbi
    touch ${sample_id}.${interval_bed.baseName}.g.vcf.gz ${sample_id}.${interval_bed.baseName}.g.vcf.gz.tbi
    """
}
