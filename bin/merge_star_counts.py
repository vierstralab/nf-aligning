#!/usr/bin/env python3
"""
Combine STAR `ReadsPerGene.out.tab` tables.

  sum   Add up the per-run tables of one sample (several SRA runs / lanes).
        Output columns: gene_id, unstranded, forward, reverse
        (STAR columns 2, 3 and 4 respectively).
  join  Combine per-sample tables from `sum` into a genes x samples matrix,
        taking one of the three count columns.
"""
import argparse
import csv
import os
import sys
from collections import OrderedDict

COLUMNS = ["unstranded", "forward", "reverse"]
STAR_SUMMARY_ROWS = {"N_unmapped", "N_multimapping", "N_noFeature", "N_ambiguous"}
SUFFIX = ".ReadsPerGene.tsv"


def read_table(path, header):
    """Returns an ordered {gene_id: [count, count, count]}."""
    genes = OrderedDict()
    with open(path, newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        if header:
            next(reader)
        for row in reader:
            if not row:
                continue
            if len(row) < 4:
                sys.exit(f"{path}: expected 4 tab-separated columns, got {len(row)}: {row}")
            genes[row[0]] = [int(x) for x in row[1:4]]
    return genes


def write_table(path, header, rows):
    with open(path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def check_same_genes(reference_path, reference, path, other):
    if list(reference) != list(other):
        sys.exit(
            f"Gene lists differ between {reference_path} and {path}; "
            "all inputs must be produced with the same STAR index/annotation."
        )


def cmd_sum(args):
    first_path, total = None, None
    for path in args.files:
        table = read_table(path, header=False)
        if total is None:
            first_path = path
            total = OrderedDict((g, list(c)) for g, c in table.items())
            continue
        check_same_genes(first_path, total, path, table)
        for gene, counts in table.items():
            total[gene] = [a + b for a, b in zip(total[gene], counts)]
    write_table(args.output, ["gene_id"] + COLUMNS, ([g] + c for g, c in total.items()))


def cmd_join(args):
    idx = COLUMNS.index(args.strandedness)
    samples, first_path, genes, columns = [], None, None, []
    for path in sorted(args.files, key=os.path.basename):
        name = os.path.basename(path)
        name = name[: -len(SUFFIX)] if name.endswith(SUFFIX) else name
        table = read_table(path, header=True)
        if genes is None:
            first_path, genes = path, table
        else:
            check_same_genes(first_path, genes, path, table)
        samples.append(name)
        columns.append(table)
    rows = (
        [g] + [t[g][idx] for t in columns]
        for g in genes
        if g not in STAR_SUMMARY_ROWS
    )
    write_table(args.output, ["gene_id"] + samples, rows)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="command", required=True)

    s = sub.add_parser("sum", help="sum runs of one sample")
    s.add_argument("--output", required=True)
    s.add_argument("files", nargs="+", help="STAR ReadsPerGene.out.tab files")
    s.set_defaults(func=cmd_sum)

    j = sub.add_parser("join", help="build a genes x samples matrix")
    j.add_argument("--output", required=True)
    j.add_argument("--strandedness", choices=COLUMNS, default="unstranded")
    j.add_argument("files", nargs="+", help=f"per-sample *{SUFFIX} files from `sum`")
    j.set_defaults(func=cmd_join)

    args = p.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
