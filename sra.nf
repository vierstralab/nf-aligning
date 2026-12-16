#!/usr/bin/env nextflow
nextflow.enable.dsl = 2


/*
 * Download one SRA run (SRR/ERR/DRR) with prefetch + fasterq-dump.
 * Always emits the three possible FASTQ files (_1, _2, single); the ones that
 * do not exist for a given run are empty placeholders, which downstream
 * steps use to tell paired-end from single-end data.
 */
process symlink_or_download {
    publishDir "${params.outdir}/${sample_id}/stats/${srr}", pattern: "${metadata}"
    publishDir "${params.outdir}/${sample_id}", pattern: "${srr}/*.fastq.gz", enabled: params.publish_fastq
    cpus params.threads
    tag "${srr}"
    maxForks 4
    scratch true
    errorStrategy 'ignore'
    container "${params.container}"

    input:
        tuple val(sample_id), val(srr)
    output:
        tuple val(sample_id), val(srr), path("${srr}/${srr}_1.fastq.gz"), path("${srr}/${srr}_2.fastq.gz"), path("${srr}/${srr}.fastq.gz"), emit: fastq
        tuple val(sample_id), path(metadata), emit: meta

    script:
    metadata = "${srr}_info.json"
    """
    if prefetch -L 1 ${srr}; then
        echo 'Prefetched'
        ffq -o ${metadata} ${srr} 2>&1 || echo 'No metadata downloaded.' > ${metadata}
        fasterq-dump -L 1 -f --threads ${task.cpus} -O ${srr} ${srr} 2>&1
        find ./${srr} -name "*.fastq" -exec pigz {} \\;
    else
        touch ${metadata}
    fi
    if ! [ -d ${srr} ]; then
        mkdir ${srr}
    fi
    touch ${srr}/${srr}_1.fastq.gz
    touch ${srr}/${srr}_2.fastq.gz
    touch ${srr}/${srr}.fastq.gz
    """

    stub:
    metadata = "${srr}_info.json"
    """
    mkdir -p ${srr}
    echo '{}' > ${metadata}
    # fake paired-end run (non-empty _1/_2, empty single-end placeholder)
    echo stub | gzip > ${srr}/${srr}_1.fastq.gz
    echo stub | gzip > ${srr}/${srr}_2.fastq.gz
    touch ${srr}/${srr}.fastq.gz
    """
}


workflow downloadSRA {
    take: // [sample_id, srr]
        ids
    main:
        downloaded = symlink_or_download(ids)

        // [sample_id, align_id, r1, r2, adapterP7, adapterP5, is_paired]: input format of trimReads
        fastq = downloaded.fastq
            | filter { file(it[2]).size() + file(it[3]).size() + file(it[4]).size() != 0 }
            | map(
                it -> (file(it[2]).size() == 0) ?
                    tuple(it[0], it[1], it[4], "${projectDir}", "", "", false) :
                        tuple(it[0], it[1], it[2], it[3], "", "", true)
            )
    emit:
        fastq
        meta = downloaded.meta
}
