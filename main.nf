#!/usr/bin/env nextflow
include { alignReads } from "./aligning"
include { call_hotspots } from "./hotspots_calling"
include { trimReads } from "./trimming"
include { downloadSRA } from "./sra"
include { alignRNA } from "./rnaseq"
include { quantKallisto } from "./kallisto"
include { get_container; set_key_for_group_tuple } from "./helpers"


def remove_ambiguous_bases(adapter) {
    def x = adapter ? adapter.takeWhile { it in ['A', 'C', 'T', 'G'] } : ""
    if (x && (x != adapter)) {
        println("WARN: Adapter '${adapter}' contains ambiguous bases, using '${x}' instead")
    }
    return x
}


// Samples file (tab-separated, header). The optional `assay` column chooses the pipeline of each row:
//   chromatin (also dnase, atac) -> bwa alignment + hotspot3 (default, see params.default_assay)
//   rna (also rnaseq)            -> STAR and/or kallisto (see params.run_star, params.run_kallisto)
def normalize_assay(row) {
    def value = row.assay?.toString()?.trim() ?: params.default_assay
    def v = value.toString().trim().toLowerCase()
    if (v in ['chromatin', 'dnase', 'dnase-seq', 'dhs', 'atac', 'atac-seq']) return 'chromatin'
    if (v in ['rna', 'rna-seq', 'rnaseq']) return 'rna'
    throw new IllegalArgumentException(
        "Unknown assay '${value}' (sample_id '${row.sample_id}', align_id '${row.align_id}'): use 'chromatin' or 'rna'"
    )
}

// All rows of the samples file with a normalized `assay`; a sample_id must have a single assay
def load_samples() {
    def rows = file(params.samples_file, checkIfExists: true)
        .splitCsv(header: true, sep: '\t')
        .findAll { it.sample_id }
        .collect { row -> row + [assay: normalize_assay(row)] }
    rows.groupBy { it.sample_id }.each { id, group ->
        if (group*.assay.toSet().size() > 1) {
            throw new IllegalArgumentException("sample_id '${id}' has runs with different assays; use separate sample_ids")
        }
    }
    return rows
}

// Local FASTQ files: [sample_id, align_id, r1, r2, adapterP7, adapterP5, is_paired] in the format of trimReads
def local_reads(rows) {
    return Channel.fromList(rows.collect { row ->
        tuple(
            row.sample_id,
            row.align_id,
            row.reads1,
            row.type == 'paired' ? row.reads2 : "${row.reads1}.mock",
            remove_ambiguous_bases(row?.adapterP7),
            row.type == 'paired' ? remove_ambiguous_bases(row?.adapterP5) : "",
            row.type == 'paired'
        )
    })
        | unique { it[1] }
        | set_key_for_group_tuple
}


// SRA runs: [sample_id, srr]
def sra_runs(rows) {
    return Channel.fromList(rows.collect { row -> tuple(row.sample_id, row.align_id) })
        | unique { it[1] }
        | set_key_for_group_tuple
}


// RNA-seq on trimmed reads: STAR alignment (params.run_star) and/or kallisto quantification (params.run_kallisto)
workflow rnaPipeline {
    take:
        trimmed_reads
    main:
        if (!params.run_star && !params.run_kallisto) {
            error "Nothing to do: enable params.run_star and/or params.run_kallisto"
        }
        if (params.run_star) {
            alignRNA(trimmed_reads)
        }
        if (params.run_kallisto) {
            quantKallisto(trimmed_reads)
        }
}


// Sends trimmed reads of each sample to the pipeline of its assay:
// chromatin accessibility: bwa -> filtering -> CRAM -> hotspot3; RNA-seq: rnaPipeline
workflow routeByAssay {
    take:
        trimmed_reads // [ag_id, r1, r2, is_paired]
    main:
        assay_of = load_samples().collectEntries { [(it.sample_id): it.assay] }
        by_assay = trimmed_reads.branch {
            chromatin: assay_of[it[0].toString()] == 'chromatin'
            rna: true
        }
        // only the pipelines that have samples are set up (and their parameters checked)
        if ('chromatin' in assay_of.values()) {
            by_assay.chromatin
                | alignReads
                | call_hotspots
        }
        if ('rna' in assay_of.values()) {
            by_assay.rna
                | rnaPipeline
        }
}


// samples_file: sample_id, align_id (SRR accession) [, assay]
workflow alignFromSRA {
    downloadSRA(sra_runs(load_samples())).fastq
        | trimReads
        | routeByAssay
}


// samples_file: sample_id, align_id, reads1, reads2, type [, adapterP7, adapterP5, assay]
workflow {
    local_reads(load_samples())
        | trimReads
        | routeByAssay
}
