#!/usr/bin/env nextflow
nextflow.enable.dsl = 2
include { bind_opts } from "./helpers"


transcriptomeContainer = bind_opts(params.transcriptome_fasta)
kallistoIndexContainer = bind_opts(params.kallisto_index)
gtfContainer = bind_opts(params.gtf_file)


/*
 * Build a kallisto index from a transcriptome (cDNA) FASTA.
 * Only used when params.kallisto_index is not set.
 */
process kallisto_build_index {
    container "${params.container}"
    containerOptions "${transcriptomeContainer}"
    scratch true
    publishDir "${params.outdir}", mode: "copy"

    output:
        path("kallisto.idx"), emit: index

    script:
    """
    kallisto index \
        -i kallisto.idx \
        -k ${params.kallisto_kmer} \
        ${params.transcriptome_fasta}
    """

    stub:
    """
    touch kallisto.idx
    """
}


/*
 * Quantify all runs of one sample in a single kallisto call
 * (kallisto pools multiple FASTQ files into one set of estimates).
 */
process kallisto_quant {
    tag "${group_key}"
    cpus params.kallisto_threads
    scratch true
    container "${params.container}"
    containerOptions "${kallistoIndexContainer}"
    publishDir "${params.outdir}/${group_key}"

    input:
        tuple val(group_key), path(r1s), path(r2s), val(is_paired), path(kallisto_index)

    output:
        tuple val(group_key), path(outdir)

    script:
    outdir = "${group_key}.kallisto"
    (reads, layout) = kallisto_reads(r1s, r2s, is_paired)
    strand = ["unstranded": "", "forward": "--fr-stranded", "reverse": "--rf-stranded"][params.rna_strandedness]
    """
    kallisto quant \
        -i ${kallisto_index} \
        -o ${outdir} \
        -t ${task.cpus} \
        -b ${params.kallisto_bootstraps} \
        ${strand} \
        ${layout} \
        ${params.kallisto_extra_args} \
        ${reads}
    """

    stub:
    outdir = "${group_key}.kallisto"
    """
    mkdir ${outdir}
    printf 'target_id\\tlength\\teff_length\\test_counts\\ttpm\\nTX1.1\\t1000\\t800\\t10\\t100\\nTX2.1\\t2000\\t1800\\t30\\t300\\nTX3.1\\t500\\t300\\t5\\t50\\n' > ${outdir}/abundance.tsv
    echo '{}' > ${outdir}/run_info.json
    """
}


// Read files and layout flags for kallisto quant. Paired runs are passed as
// consecutive r1 r2 pairs; single-end needs the fragment length distribution.
def kallisto_reads(r1s, r2s, is_paired) {
    def r1l = (r1s instanceof List) ? r1s : [r1s]
    def r2l = (r2s instanceof List) ? r2s : [r2s]
    def paired = (is_paired instanceof List) ? is_paired : [is_paired]
    if (paired.toSet().size() != 1) {
        throw new IllegalArgumentException("Sample mixes paired-end and single-end runs; kallisto needs one layout per sample")
    }
    if (paired[0]) {
        return [[r1l, r2l].transpose().flatten().collect { it.name }.join(" "), ""]
    }
    return [r1l.collect { it.name }.join(" "),
            "--single -l ${params.kallisto_fragment_length} -s ${params.kallisto_fragment_sd}"]
}


/*
 * Transcript (and, with a GTF, gene) level count / TPM matrices for all samples.
 */
process kallisto_matrix {
    container "${params.container}"
    containerOptions "${gtfContainer}"
    publishDir "${params.outdir}"

    input:
        path(quant_dirs)

    output:
        path("rnaseq.kallisto.*.tsv")

    script:
    gtf = params.gtf_file ? "--gtf ${params.gtf_file}" : ""
    """
    python3 ${projectDir}/bin/merge_kallisto.py \
        --output-prefix rnaseq.kallisto \
        ${gtf} \
        ${quant_dirs}
    """

    stub:
    gtf = params.gtf_file ? "--gtf ${params.gtf_file}" : ""
    """
    python3 ${projectDir}/bin/merge_kallisto.py \
        --output-prefix rnaseq.kallisto \
        ${gtf} \
        ${quant_dirs}
    """
}


workflow quantKallisto {
    take: // output of trimReads: [ag_id, r1, r2, is_paired]
        trimmed_reads
    main:
        if (!(params.rna_strandedness in ["unstranded", "forward", "reverse"])) {
            error "params.rna_strandedness must be one of: unstranded, forward, reverse (got '${params.rna_strandedness}')"
        }
        if (params.kallisto_index) {
            index = Channel.value(file(params.kallisto_index, checkIfExists: true))
        } else {
            if (!params.transcriptome_fasta) {
                error "Set either params.kallisto_index or params.transcriptome_fasta"
            }
            index = kallisto_build_index().index
        }

        quant = trimmed_reads
            | groupTuple()
            | combine(index)
            | kallisto_quant

        matrices = quant
            | map { it -> it[1] }
            | collect
            | kallisto_matrix
    emit:
        quant
        matrices
}
