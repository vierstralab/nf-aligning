#!/usr/bin/env python3
"""
Add up STAR `ReadsPerGene.out.tab` tables of one sample (several SRA runs / lanes).
Output columns: gene_id, unstranded, forward, reverse (STAR columns 2, 3 and 4).
"""
import argparse
import csv
import sys
from collections import OrderedDict

COLUMNS = ["unstranded", "forward", "reverse"]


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


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--output", required=True)
    p.add_argument("files", nargs="+", help="STAR ReadsPerGene.out.tab files")
    args = p.parse_args()
    cmd_sum(args)


if __name__ == "__main__":
    main()
