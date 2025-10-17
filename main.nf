#!/usr/bin/env nextflow
nextflow.enable.dsl=2

Channel
  .fromFilePairs("${params.reads_dir}/*_R{1,2}_001.fastq.gz", flat: true)
  .set { read_pairs }

workflow {
    step1 = fastp(read_pairs)
    saved1 = save_step1(step1)

    step2 = bwa_mem(step1)
    saved2 = save_step2(step2)

    step3 = sort_order(step2)
    saved3 = save_step3(step3)

    step4 = add_readgroups(step3)
    saved4 = save_step4(step4)

    step5 = mark_duplicates(step4)
    saved5 = save_step5(step5)

    step6 = split_ncigar(step5)
    saved6 = save_step6(step6)

    step7 = base_recal(step6)
    saved7 = save_step7(step7)

    step8_input = step7.join(step6, by: 0)
    step8 = apply_bqsr(step8_input)
    saved8 = save_step8(step8)

    step9 = haplotype_call(step8)
    saved9 = save_step9(step9)
}

// WES Processing Steps

process fastp {
    tag "$sample_id"
    label 'wes_job'

    input:
    tuple val(sample_id), path(read1), path(read2)

    output:
    tuple val(sample_id),
          path("${sample_id}_R1_trimmed.fastq.gz"),
          path("${sample_id}_R2_trimmed.fastq.gz"),
          path("${sample_id}_fastp.json"),
          path("${sample_id}_fastp.html")

    script:
    """
    module load fastp

    fastp \
        --in1 ${read1} \
        --in2 ${read2} \
        --out1 ${sample_id}_R1_trimmed.fastq.gz \
        --out2 ${sample_id}_R2_trimmed.fastq.gz \
        --json ${sample_id}_fastp.json \
        --html ${sample_id}_fastp.html \
        --thread ${task.cpus}
    """
}

process bwa_mem {
    tag "$sample_id"
    label 'wes_job'

    input:
    tuple val(sample_id), path(read1), path(read2)

    output:
    tuple val(sample_id), path("${sample_id}_aligned.bam")

    script:
    """
    module load bwa
    module load samtools

    bwa mem -t ${task.cpus} ${params.bwa_index} \
        ${read1} ${read2} \
        | samtools view -bS - > ${sample_id}_aligned.bam
    """
}

process sort_order {
    tag "$sample_id"
    label 'wes_job'

    input:
    tuple val(sample_id), path(bam)

    output:
    tuple val(sample_id), path("${sample_id}_sorted.bam")

    script:
    """
    gatk SortSam \
        -I ${bam} \
        -O ${sample_id}_sorted.bam \
        --SORT_ORDER coordinate
    """
}

process mark_duplicates {
    tag "$sample_id"
    label 'wes_job'

    input:
    tuple val(sample_id), path(bam)

    output:
    tuple val(sample_id), path("${sample_id}_dedup.bam")

    script:
    """
    gatk MarkDuplicates \
        -I ${bam} \
        -O ${sample_id}_dedup.bam \
        -M ${sample_id}_metrics.txt \
        --REMOVE_DUPLICATES true
    """
}

process split_ncigar {
    tag "$sample_id"
    label 'wes_job'

    input:
    tuple val(sample_id), path(bam)

    output:
    tuple val(sample_id), path("${sample_id}_split.bam")

    script:
    """
    gatk SplitNCigarReads \
        -R ${params.bwa_index} \
        -I ${bam} \
        -O ${sample_id}_split.bam
    """
}

process add_readgroups {
    tag "$sample_id"
    label 'wes_job'

    input:
    tuple val(sample_id), path(bam)

    output:
    tuple val(sample_id), path("${sample_id}_RG.bam")

    script:
    """
    module load samtools

    gatk AddOrReplaceReadGroups \
        -I ${bam} \
        -O ${sample_id}_RG.bam \
        -RGID ${sample_id} -RGLB lib1 -RGPL ILLUMINA -RGPU unit1 -RGSM ${sample_id}

    
    samtools index ${sample_id}_RG.bam
    """
}

process base_recal {
    tag "$sample_id"
    label 'wes_job'

    input:
    tuple val(sample_id), path(bam)

    output:
    tuple val(sample_id), path("${sample_id}_recal_data.table")

    script:
    """
    gatk BaseRecalibrator \
        -R ${params.bwa_index} \
        -I ${bam} \
        --known-sites ${params.dbsnp} \
        --known-sites ${params.mills} \
        -O ${sample_id}_recal_data.table
    """
}

process apply_bqsr {
    tag "$sample_id"
    label 'wes_job'

    input:
    tuple val(sample_id), path(recal_table), path(bam)

    output:
    tuple val(sample_id), path("${sample_id}_bqsr.bam")

    script:
    """
    gatk ApplyBQSR \
        -R ${params.bwa_index} \
        -I ${bam} \
        --bqsr-recal-file ${recal_table} \
        -O ${sample_id}_bqsr.bam
    """
}

process haplotype_call {
    tag "$sample_id"
    label 'wes_job'

    input:
    tuple val(sample_id), path(bam)

    output:
    tuple val(sample_id), path("${sample_id}_raw_variants.vcf")

    script:
    """
    gatk HaplotypeCaller \
        -R ${params.bwa_index} \
        -I ${bam} \
        -O ${sample_id}_raw_variants.vcf \
        -ERC GVCF
    """
}

// Save steps using publishDir after each process
process save_step1 {
    tag "$sample_id"
    label 'wes_job'
    input: tuple val(sample_id), path(files)
    output: tuple val(sample_id), path(files)
    publishDir { "${params.results_dir}/step1" }, mode: 'copy'
    script: 
    """ 
    echo "Saved step 1 outputs for ${sample_id}" 
    
    """
}
 
process save_step2 {
    tag "$sample_id"
    label 'wes_job'
    input: tuple val(sample_id), path(files)
    output: val(sample_id)
    publishDir { "${params.results_dir}/step2" }, mode: 'copy'
    script: 
    """ 
    echo "Saved step 2 outputs for ${sample_id}" 
    
    """
}

process save_step3 {
    tag "$sample_id"
    label 'wes_job'
    input: tuple val(sample_id), path(files)
    output: val(sample_id)
    publishDir { "${params.results_dir}/step3" }, mode: 'copy'
    script: 
    """ 
    echo "Saved step 3 outputs for ${sample_id}" 
    
    """
}

process save_step4 {
    tag "$sample_id"
    label 'wes_job'
    input: tuple val(sample_id), path(files)
    output: val(sample_id)
    publishDir { "${params.results_dir}/step4" }, mode: 'copy'
    script: 
    """ 
    echo "Saved step 4 outputs for ${sample_id}" 
    
    """
}

process save_step5 {
    tag "$sample_id"
    label 'wes_job'
    input: tuple val(sample_id), path(files)
    output: val(sample_id)
    publishDir { "${params.results_dir}/step5" }, mode: 'copy'
    script: 
    """ 
    echo "Saved step 5 outputs for ${sample_id}" 
    
    """
}

process save_step6 {
    tag "$sample_id"
    label 'wes_job'
    input: tuple val(sample_id), path(files)
    output: val(sample_id)
    publishDir { "${params.results_dir}/step6" }, mode: 'copy'
    script: 
    """ 
    echo "Saved step 6 outputs for ${sample_id}" 
    
    """
}

process save_step7 {
    tag "$sample_id"
    label 'wes_job'
    input: tuple val(sample_id), path(files)
    output: val(sample_id)
    publishDir { "${params.results_dir}/step7" }, mode: 'copy'
    script: 
    """ 
    echo "Saved step 7 outputs for ${sample_id}" 
    
    """
}

process save_step8 {
    tag "$sample_id"
    label 'wes_job'
    input: tuple val(sample_id), path(files)
    output: val(sample_id)
    publishDir { "${params.results_dir}/step8" }, mode: 'copy'
    script: 
    """ 
    echo "Saved step 8 outputs for ${sample_id}" 
    
    """
}

process save_step9 {
    tag "$sample_id"
    label 'wes_job'
    input: tuple val(sample_id), path(vcf)
    output: path(vcf)
    publishDir { "${params.results_dir}/step9" }, mode: 'copy'
    script: """ echo "Saved step 9 VCF: ${vcf}" """
}

workflow.onComplete {
    println "Pipeline completed. Cleaning up work directory..."
    def workDir = workflow.workDir
    if (workDir.exists()) {
        println "Removing work directory: $workDir"
        workDir.deleteDir()
    } else {
        println "Work directory not found."
    }
}