process KOURAMI {
    label 'process_high'
    publishDir "${params.outdir}/kourami", mode: 'copy'

    input:
    tuple val(sample_id), path(bam), path(bai)

    output:
    path("${bam_name}"), emit: all_files
    path("${bam_name}/${bam_name}.result"), emit: result

    script:
    bam_name = bam.name.replace('.sorted.dedup.bam', '')


    """
    # Preparation of HLA reads
    /app/kourami/scripts/alignAndExtract_hs38DH_r_work.sh  \
    -d /app/kourami/db   -r /app/kourami/resources/hs38DH.fa  -o /tmp  \
    -t ${task.cpus}  ${bam} ${bam_name}_HLA.bam

    # to save HLA bam file
    mkdir ${bam_name}
    mv ${bam_name}_HLA.bam ${bam_name}

    # Main command:
    java -jar /app/kourami/target/Kourami.jar -d /app/kourami/db     -o ${bam_name}/${bam_name}      --additionalLoci     ${bam_name}/${bam_name}_HLA.bam 


    """
}
