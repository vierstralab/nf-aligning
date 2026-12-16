#!/usr/bin/env python3
"""
Combine kallisto `abundance.tsv` files (one `<sample>.kallisto/` directory per
sample) into genes/transcripts x samples matrices.

Writes `<prefix>.transcript_counts.tsv` and `<prefix>.transcript_tpm.tsv`.
With --gtf also `<prefix>.gene_counts.tsv` and `<prefix>.gene_tpm.tsv`, where
transcripts are summed per gene (estimated counts and TPM are both additive).
For differential expression prefer tximport on the per-sample directories,
which also corrects for transcript length differences between conditions.
"""
import argparse
import csv
import os
import re
import sys
from collections import OrderedDict, defaultdict

SUFFIX = ".kallisto"


def read_abundance(directory):
    path = os.path.join(directory, "abundance.tsv")
    if not os.path.exists(path):
        sys.exit(f"{path} not found")
    counts, tpm = OrderedDict(), OrderedDict()
    with open(path, newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            # GENCODE-style FASTA headers are pipe separated: ENST|ENSG|...
            tid = row["target_id"].split("|")[0]
            counts[tid] = float(row["est_counts"])
            tpm[tid] = float(row["tpm"])
    return counts, tpm


def read_tx2gene(gtf):
    mapping = {}
    attr = re.compile(r'(\w+) "([^"]*)"')
    with open(gtf) as f:
        for line in f:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9 or cols[2] not in ("transcript", "exon"):
                continue
            a = dict(attr.findall(cols[8]))
            if "transcript_id" in a and "gene_id" in a:
                mapping[a["transcript_id"]] = a["gene_id"]
    return mapping


def fmt(x):
    return f"{x:.6g}"


def write_matrix(path, samples, rows):
    with open(path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["id"] + samples)
        for key, values in rows:
            w.writerow([key] + [fmt(v) for v in values])


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--output-prefix", required=True)
    p.add_argument("--gtf", help="annotation used to aggregate transcripts to genes")
    p.add_argument("dirs", nargs="+", help=f"kallisto output directories named <sample>{SUFFIX}")
    args = p.parse_args()

    dirs = sorted(args.dirs, key=lambda d: os.path.basename(d.rstrip("/")))
    samples, counts, tpms = [], [], []
    for d in dirs:
        name = os.path.basename(d.rstrip("/"))
        samples.append(name[: -len(SUFFIX)] if name.endswith(SUFFIX) else name)
        c, t = read_abundance(d)
        if counts and list(c) != list(counts[0]):
            sys.exit(f"{d}: transcript list differs from {dirs[0]}; use one kallisto index for all samples")
        counts.append(c)
        tpms.append(t)

    ids = list(counts[0])
    write_matrix(f"{args.output_prefix}.transcript_counts.tsv", samples, ((i, [c[i] for c in counts]) for i in ids))
    write_matrix(f"{args.output_prefix}.transcript_tpm.tsv", samples, ((i, [t[i] for t in tpms]) for i in ids))

    if args.gtf:
        tx2gene = read_tx2gene(args.gtf)
        missing = [i for i in ids if i not in tx2gene]
        if missing:
            sys.exit(
                f"{len(missing)} of {len(ids)} kallisto transcripts are not in {args.gtf} "
                f"(e.g. {missing[:3]}); the transcriptome FASTA and GTF must be the same release"
            )
        for label, tables in (("counts", counts), ("tpm", tpms)):
            genes = defaultdict(lambda: [0.0] * len(samples))
            for i in ids:
                g = genes[tx2gene[i]]
                for k, table in enumerate(tables):
                    g[k] += table[i]
            write_matrix(f"{args.output_prefix}.gene_{label}.tsv", samples, sorted(genes.items()))


if __name__ == "__main__":
    main()
