nextflow.enable.dsl=2

workflow {
    // 1. Prepare Reference Bundle (FASTA + FAI + TRF)
    // Using file() ensures Nextflow tracks these as dependencies
    ch_ref_bundle = [ file(params.ref), file("${params.ref}.fai") ]
    ch_trf_bed    = file(params.trf_bed)

    // 2. Parse TSV Samplesheet: [sample_id, [bam1, bam2, ...]]
    ch_samples = Channel.fromPath(params.samplesheet)
        .splitCsv(header: true, sep: '\t')
        .map { row -> tuple(row.sample, file(row.bam)) }
        .groupTuple()

    // 3. Alignment
    ALIGN_PBMM2(ch_samples, ch_ref_bundle)

    // 4. Structural Variant Calling
    RUN_PBSV(ALIGN_PBMM2.out.bam_bai, ch_ref_bundle, ch_trf_bed)
   // RUN_SNIFFLES(ALIGN_PBMM2.out.bam_bai, ch_ref_bundle)
}

process ALIGN_PBMM2 {
    tag "$sample_id"
    publishDir "${params.outdir}/aligned", mode: 'copy'

    input:
    tuple val(sample_id), path(bams)
    path ref_bundle

    output:
    tuple val(sample_id), path("${sample_id}.aligned.bam"), path("${sample_id}.aligned.bam.bai"), emit: bam_bai

    script:
    def fasta = ref_bundle[0]
    """
    # Create a text file containing the paths of all input BAMs
    # This avoids the "too many arguments" error
    echo "${bams.join('\n')}" > bam_list.fofn

    # Pass the text file to pbmm2
    pbmm2 align ${fasta} bam_list.fofn ${sample_id}.aligned.bam \
        --sort --preset HIFI \
        --sample ${sample_id}

    # Standardize index name
    if [ -f ${sample_id}.aligned.bam.index ]; then
        mv ${sample_id}.aligned.bam.index ${sample_id}.aligned.bam.bai
    fi
    """
}


process RUN_PBSV {
    tag "$sample_id"
    publishDir "${params.outdir}/pbsv", mode: 'copy'

    input:
    tuple val(sample_id), path(bam), path(bai)
    path ref_bundle
    path trf_bed 

    output:
    path "${sample_id}.pbsv.vcf"

    script:
    def fasta = ref_bundle[0]
    """
    pbsv discover ${bam} ${sample_id}.svsig.gz --tandem-repeats ${trf_bed}
    pbsv call -j 8 --ccs -A 1 -O 1 -B 1 -S 0 -P 2 --gt-min-reads 1 ${fasta} ${sample_id}.svsig.gz ${sample_id}.pbsv.vcf
    """
}

process RUN_SNIFFLES {
    tag "$sample_id"
    publishDir "${params.outdir}/sniffles", mode: 'copy'

    input:
    tuple val(sample_id), path(bam), path(bai)
    path ref_bundle

    output:
    path "${sample_id}.sniffles.vcf"

    script:
    def fasta = ref_bundle[0]
    """
    sniffles --input ${bam} --vcf ${sample_id}.sniffles.vcf --reference ${fasta}
    """
}
