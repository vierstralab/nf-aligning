#!/usr/bin/env nextflow
nextflow.enable.dsl = 2
include { bind_opts } from "./helpers"

genomeContainer = bind_opts(params.genome_fasta_file)
gtfContainer = bind_opts(params.gtf_file)
starIndexContainer = bind_opts(params.star_index)


/*
 * Build a STAR index (with splice junctions from the GTF).
 * Only used when params.star_index is not set. Re-use the published
 * ${params.outdir}/star_index afterwards by setting params.star_index.
 */
process star_generate_index {
    label "star"
    cpus params.star_threads
    scratch true
    container "${params.container}"
    containerOptions "${genomeContainer} ${gtfContainer}"
    publishDir "${params.outdir}", mode: "copy"

    output:
        path("star_index"), emit: index

    script:
    """
    mkdir star_index
    STAR \
        --runMode genomeGenerate \
        --runThreadN ${task.cpus} \
        --genomeDir star_index \
        --genomeFastaFiles ${params.genome_fasta_file} \
        --sjdbGTFfile ${params.gtf_file} \
        --sjdbOverhang ${params.star_sjdb_overhang} \
        --genomeSAindexNbases ${params.star_genome_sa_index_nbases}
    """

    stub:
    """
    mkdir star_index
    touch star_index/SA
    """
}


/*
 * Splice-aware alignment of one (trimmed) run with STAR.
 * Parameters follow the ENCODE long RNA-seq pipeline. Gene-level counts
 * (all three strandedness options) come from --quantMode GeneCounts.
 */
process star_align {
    label "star"
    cpus params.star_threads
    tag "${group_key}:${prefix}"
    scratch true
    container "${params.container}"
    containerOptions "${starIndexContainer}"
    publishDir "${params.outdir}/${group_key}/stats/${prefix}", pattern: "*.{Log.final.out,SJ.out.tab}"

    input:
        tuple val(group_key), path(r1), path(r2), val(is_paired), path(star_index)

    output:
        tuple val(group_key), path("${prefix}.Aligned.sortedByCoord.out.bam"), emit: bam
        tuple val(group_key), path("${prefix}.ReadsPerGene.out.tab"), emit: counts
        tuple val(group_key), path("${prefix}.Log.final.out"), path("${prefix}.SJ.out.tab"), emit: logs

    script:
    prefix = r1.name.replaceFirst(/\.1\.trimmed\.fastq\.gz$/, "")
    reads = is_paired ? "${r1} ${r2}" : "${r1}"
    """
    STAR \
        --runThreadN ${task.cpus} \
        --genomeDir ${star_index} \
        --readFilesIn ${reads} \
        --readFilesCommand zcat \
        --outFileNamePrefix ${prefix}. \
        --outSAMtype BAM SortedByCoordinate \
        --outSAMattributes NH HI AS NM MD \
        --outSAMunmapped Within \
        --outSAMheaderHD @HD VN:1.4 SO:coordinate \
        --outSAMattrRGline ID:${prefix} SM:${group_key} \
        --outFilterType BySJout \
        --outFilterMultimapNmax 20 \
        --outFilterMismatchNmax 999 \
        --outFilterMismatchNoverReadLmax 0.04 \
        --alignSJoverhangMin 8 \
        --alignSJDBoverhangMin 1 \
        --alignIntronMin 20 \
        --alignIntronMax 1000000 \
        --alignMatesGapMax 1000000 \
        --sjdbScore 1 \
        --quantMode GeneCounts \
        ${params.star_extra_args}
    """

    stub:
    prefix = r1.name.replaceFirst(/\.1\.trimmed\.fastq\.gz$/, "")
    """
    touch ${prefix}.Aligned.sortedByCoord.out.bam ${prefix}.Log.final.out ${prefix}.SJ.out.tab
    printf 'N_unmapped\\t0\\t0\\t0\\nN_multimapping\\t0\\t0\\t0\\nN_noFeature\\t0\\t0\\t0\\nN_ambiguous\\t0\\t0\\t0\\nGENE1\\t10\\t4\\t6\\nGENE2\\t20\\t15\\t5\\n' > ${prefix}.ReadsPerGene.out.tab
    """
}


/*
 * Merge the runs of one sample (coordinate-sorted inputs stay sorted).
 */
process merge_rna_bam {
    tag "${group_key}"
    container "${params.container}"
    cpus 2
    publishDir "${params.outdir}/${group_key}", pattern: "${name}*"

    input:
        tuple val(group_key), path(bamfiles)

    output:
        tuple val(group_key), path(name), path("${name}.bai")

    script:
    name = "${group_key}.star.bam"
    n_files = (bamfiles instanceof List) ? bamfiles.size() : 1
    if (n_files > 1) {
    """
    samtools merge -@ ${task.cpus} ${name} ${bamfiles}
    samtools index -@ ${task.cpus} ${name}
    """
    } else {
    """
    ln -s \$(readlink -f ${bamfiles}) ${name}
    samtools index -@ ${task.cpus} ${name}
    """
    }

    stub:
    name = "${group_key}.star.bam"
    """
    touch ${name} ${name}.bai
    """
}


/*
 * Sum STAR gene counts over the runs of one sample.
 */
process merge_gene_counts {
    tag "${group_key}"
    container "${params.container}"
    publishDir "${params.outdir}/${group_key}"

    input:
        tuple val(group_key), path(counts)

    output:
        path(name)

    script:
    name = "${group_key}.ReadsPerGene.tsv"
    """
    python3 ${projectDir}/bin/merge_star_counts.py sum --output ${name} ${counts}
    """

    stub:
    name = "${group_key}.ReadsPerGene.tsv"
    """
    python3 ${projectDir}/bin/merge_star_counts.py sum --output ${name} ${counts}
    """
}


/*
 * Genes x samples count matrix for the whole run.
 */
process gene_count_matrix {
    container "${params.container}"
    publishDir "${params.outdir}"

    input:
        path(sample_counts)

    output:
        path(name)

    script:
    name = "rnaseq.gene_counts.${params.rna_strandedness}.tsv"
    """
    python3 ${projectDir}/bin/merge_star_counts.py join \
        --strandedness ${params.rna_strandedness} \
        --output ${name} \
        ${sample_counts}
    """

    stub:
    name = "rnaseq.gene_counts.${params.rna_strandedness}.tsv"
    """
    python3 ${projectDir}/bin/merge_star_counts.py join \
        --strandedness ${params.rna_strandedness} \
        --output ${name} \
        ${sample_counts}
    """
}


workflow alignRNA {
    take: // output of trimReads: [ag_id, r1, r2, is_paired]
        trimmed_reads
    main:
        if (!(params.rna_strandedness in ["unstranded", "forward", "reverse"])) {
            error "params.rna_strandedness must be one of: unstranded, forward, reverse (got '${params.rna_strandedness}')"
        }
        if (params.star_index) {
            star_index = Channel.value(file(params.star_index, checkIfExists: true))
        } else {
            if (!params.gtf_file) {
                error "Set either params.star_index or both params.genome_fasta_file and params.gtf_file"
            }
            star_index = star_generate_index().index
        }

        aligned = star_align(trimmed_reads.combine(star_index))

        bam = aligned.bam
            | groupTuple()
            | merge_rna_bam

        counts = aligned.counts
            | groupTuple()
            | merge_gene_counts

        matrix = counts
            | collect
            | gene_count_matrix
    emit:
        bam
        counts
        matrix
}
