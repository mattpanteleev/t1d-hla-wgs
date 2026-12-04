process HLAHD {
    label 'process_cpus'
    publishDir "${params.outdir}", mode: 'copy'

    input:
    tuple val(sample_id), path(bam), path(bai)

    output:
    path("hlahd/${bam_name}"), emit: all_files
    path("hlahd/${bam_name}/result/${bam_name}_final.result.txt"), emit: result

    script:
    bam_name = bam.name.replace('.sorted.dedup.bam', '')


    """
    hlahd_prep.sh $bam
    mkdir ${bam_name}

    # main command:
    /app/hlahd.1.7.1/bin/hlahd.sh \
    -t "${task.cpus}" \
    -m 10 \
    -c 0.95 \
    -f /freq_data \
    "${bam_name}_R1.fq" \
    "${bam_name}_R2.fq" \
    /app/hlahd.1.7.1/HLA_gene.split.3.50.0.txt \
    /dictionary \
    ${bam_name} \
    ${bam_name}

    mkdir -p hlahd/${bam_name}
    mv ${bam_name}/${bam_name}/* hlahd/${bam_name}
    """
}
