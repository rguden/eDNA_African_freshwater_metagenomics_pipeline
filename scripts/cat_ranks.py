#!/usr/bin/env python3
"""Turn CAT/BAT/RAT classification lineages (taxid paths) into one column per rank.

Standard library only. Replaces the awk blocks of the *_summary_structured steps and keeps their output:

  cat_ranks.py table --input X.classification.txt --taxonomy-dir TAX --id-column contig --out OUT.tsv
  cat_ranks.py merge --dir SUMMARY_DIR --out SUMMARY_DIR/all_samples.taxonomy_structured.tsv

table: column 1 is the contig or bin, column 4 the ;-separated taxid lineage. Each taxid is looked
up in TAX/names.dmp (scientific names) and TAX/nodes.dmp (ranks). Taxids the taxonomy does not
know, including CAT's starred taxids such as "2759*", are not resolved, exactly as before.
Lines starting with '#' and the first line (the header) are skipped.

merge: concatenates every <sample>.taxonomy_structured.tsv in DIR (sorted, never the merged file
itself) with a leading `sample` column. With no input, writes the header only.
"""
import argparse
import glob
import os
import sys
import tempfile

RANKS = ["superkingdom", "kingdom", "phylum", "class", "order", "family", "genus", "species"]
MERGED_NAME = "all_samples.taxonomy_structured.tsv"


def load_taxonomy(tax_dir):
    names, ranks = {}, {}
    names_p, nodes_p = os.path.join(tax_dir, "names.dmp"), os.path.join(tax_dir, "nodes.dmp")
    for p in (names_p, nodes_p):
        if not os.path.isfile(p) or os.path.getsize(p) == 0:
            sys.exit("ERROR: %s missing" % p)
    with open(names_p) as fh:
        for line in fh:
            f = [x.strip() for x in line.rstrip("\n").split("|")]
            if len(f) >= 4 and f[3] == "scientific name":
                names[f[0]] = f[1]
    with open(nodes_p) as fh:
        for line in fh:
            f = [x.strip() for x in line.rstrip("\n").split("|")]
            if len(f) >= 3:
                ranks[f[0]] = f[2]
    return names, ranks


def atomic_write(path, lines):
    d = os.path.dirname(os.path.abspath(path))
    fd, tmp = tempfile.mkstemp(prefix="." + os.path.basename(path) + ".", dir=d)
    with os.fdopen(fd, "w", newline="") as fh:
        fh.writelines(lines)
    os.replace(tmp, path)


def table(a):
    names, ranks = load_taxonomy(a.taxonomy_dir)
    out = ["\t".join([a.id_column] + RANKS) + "\n"]
    with open(a.input) as fh:
        for i, line in enumerate(fh):
            if i == 0 or line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 4:
                out.append("\t".join([f[0]] + ["NA"] * len(RANKS)) + "\n")
                continue
            got = dict.fromkeys(RANKS, "NA")
            for t in f[3].replace(" ", "").split(";"):
                r = ranks.get(t)
                if r in got:
                    got[r] = names.get(t, "")
            out.append("\t".join([f[0]] + [got[r] for r in RANKS]) + "\n")
    atomic_write(a.out, out)
    print("wrote %s (%d entries)" % (a.out, len(out) - 1))


def merge(a):
    files = [p for p in sorted(glob.glob(os.path.join(a.dir, "*.taxonomy_structured.tsv")))
             if os.path.basename(p) != MERGED_NAME and os.path.abspath(p) != os.path.abspath(a.out)
             and os.path.getsize(p) > 0]
    out, header = [], None
    for p in files:
        sample = os.path.basename(p)[:-len(".taxonomy_structured.tsv")]
        with open(p) as fh:
            first = fh.readline().rstrip("\n")
            if header is None:
                header = "sample\t" + first + "\n"
            for line in fh:
                if line.strip():
                    out.append(sample + "\t" + line.rstrip("\n") + "\n")
    if header is None:
        header = "\t".join(["sample", a.id_column] + RANKS) + "\n"
    atomic_write(a.out, [header] + out)
    print("merged %d files, %d rows -> %s" % (len(files), len(out), a.out))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("table")
    p.add_argument("--input", required=True)
    p.add_argument("--taxonomy-dir", required=True)
    p.add_argument("--id-column", default="contig")
    p.add_argument("--out", required=True)
    p = sub.add_parser("merge")
    p.add_argument("--dir", required=True)
    p.add_argument("--id-column", default="bin")
    p.add_argument("--out", required=True)
    a = ap.parse_args()
    {"table": table, "merge": merge}[a.cmd](a)


if __name__ == "__main__":
    main()
