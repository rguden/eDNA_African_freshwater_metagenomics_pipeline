#!/usr/bin/env python3
"""Compact tables from the read-classification steps. Standard library only.

readclass_summarise.py kaiju   OUT KAIJU_DB_DIR
readclass_summarise.py compare OUT -
readclass_summarise.py gather  OUT GTDB_TAXONOMY_TSV

OUT is the read-classification folder written by the readclass_* pipeline steps
(counts/, kaiju/, compare/, gather/). Pairs listed in the environment variable
BLANK_PAIRS (comma-separated pair/site names, e.g. "C-08") are flagged as field
blanks in the similarity table.
"""
import csv
import glob
import os
import sys
from collections import defaultdict

csv.field_size_limit(10 ** 9)
DOMAINS = {"2": "Bacteria", "2157": "Archaea", "2759": "Eukaryota", "10239": "Viruses"}
BLANK_PAIRS = {x.strip() for x in os.environ.get("BLANK_PAIRS", "").split(",") if x.strip()}


def design(out):
    """library -> (pair, arm, reads before, reads >= 100 bp, reads used)"""
    d = {}
    for f in glob.glob(os.path.join(out, "counts", "*.tsv")):
        pair, lib, arm, total, kept, used = open(f).read().rstrip("\n").split("\t")
        d[lib] = (pair, arm, int(total), int(kept), int(used))
    if not d:
        sys.exit("ERROR: no count files")
    return d


def order(d):
    return sorted(d, key=lambda x: (d[x][0], d[x][1] != "standard"))


def write(path, header, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)
    print("wrote", path, len(rows), "rows")


def kaiju(out, db):
    d = design(out)
    parent, rank, name, merged = {}, {}, {}, {}
    with open(os.path.join(db, "nodes.dmp")) as fh:
        for line in fh:
            p = line.split("\t|\t")
            parent[p[0]], rank[p[0]] = p[1], p[2]
    with open(os.path.join(db, "names.dmp")) as fh:
        for line in fh:
            p = line.rstrip("\t|\n").split("\t|\t")
            if p[3] == "scientific name":
                name[p[0]] = p[1]
    with open(os.path.join(db, "merged.dmp")) as fh:
        for line in fh:
            p = line.split("\t|")
            merged[p[0].strip()] = p[1].strip()
    cache = {}

    def lineage(t):
        if t not in cache:
            dom = phy = cla = None
            x = merged.get(t, t)
            while x in parent and x != "1":
                if rank[x] == "phylum":
                    phy = name.get(x, x)
                elif rank[x] == "class":
                    cla = name.get(x, x)
                dom = DOMAINS.get(x, dom)
                x = parent[x]
            dom = dom or "no domain"
            phy = phy or "no phylum"
            cache[t] = (dom, phy, cla or "no class")
        return cache[t]

    tot, rows = [], []
    for lib in order(d):
        f = os.path.join(out, "kaiju", lib + ".taxid_counts.tsv")
        if not os.path.exists(f):
            print("WARNING: no Kaiju result for", lib)
            continue
        dom, tax, uncl, named = defaultdict(int), defaultdict(int), 0, 0
        for line in open(f):
            t, n = line.split()
            n = int(n)
            if t == "0":
                uncl += n
                continue
            key = lineage(t)
            dom[key[0]] += n
            tax[key] += n
            named += n * (key[1] != "no phylum")
        pair, arm, total, kept, used = d[lib]
        pc = lambda x: round(100 * x / used, 4)
        tot.append([pair, lib, arm, total, kept, used, pc(used - uncl), pc(named)]
                   + [pc(dom[x]) for x in ("Bacteria", "Archaea", "Eukaryota", "Viruses", "no domain")])
        rows += [[pair, lib, arm, *k, n, pc(n)] for k, n in sorted(tax.items(), key=lambda z: -z[1])]
    write(os.path.join(out, "kaiju_per_library.tsv"),
          ["pair", "library", "arm", "reads_R1", "reads_ge100bp", "reads_used", "pct_classified",
           "pct_with_phylum", "pct_bacteria", "pct_archaea", "pct_eukaryota", "pct_viruses",
           "pct_no_domain"], tot)
    write(os.path.join(out, "kaiju_phylum_class.tsv"),
          ["pair", "library", "arm", "domain", "phylum", "class", "reads", "pct_of_reads"], rows)


def compare(out, _):
    d = design(out)
    rows = []
    for f in sorted(glob.glob(os.path.join(out, "compare", "*_k*.csv"))):
        kind, k = os.path.basename(f)[:-4].split("_k")
        with open(f, newline="") as fh:
            r = csv.reader(fh)
            labels = next(r)
            m = [[float(x) for x in line] for line in r]
        if len(set(labels)) != len(labels) or any(x not in d for x in labels):
            sys.exit("ERROR: unexpected library labels in " + f)
        for i, a in enumerate(labels):
            for j in range(i + 1, len(labels)):
                b = labels[j]
                blank = bool(BLANK_PAIRS & {d[a][0], d[b][0]})
                what = "within_pair" if d[a][0] == d[b][0] else "between_pairs"
                rows.append([kind, k, a, b, d[a][0], d[b][0], d[a][1], d[b][1], what,
                             "yes" if blank else "no", m[i][j]])
    write(os.path.join(out, "sourmash_similarity.tsv"),
          ["measure", "k", "library_a", "library_b", "pair_a", "pair_b", "arm_a", "arm_b",
           "comparison", "involves_field_blank", "similarity"], rows)


def gather(out, taxonomy):
    d = design(out)
    tax = {}
    for line in open(taxonomy):
        acc, lin = line.rstrip("\n").split("\t")[:2]
        tax[acc[3:] if acc[:3] in ("RS_", "GB_") else acc] = lin.split(";")
    tot, rows = [], []
    for lib in order(d):
        f = os.path.join(out, "gather", lib + ".gather.csv")
        none = os.path.exists(os.path.join(out, "gather", lib + ".NO_MATCH"))
        if not os.path.exists(f) and not none:
            print("WARNING: no gather result for", lib)
            continue
        w = {"GTDB": 0.0, "MAG": 0.0}
        n = {"GTDB": 0, "MAG": 0}
        phy = defaultdict(float)
        if not none:
            for r in csv.DictReader(open(f, newline="")):
                acc = r["name"].split()[0]
                src = "MAG" if acc.startswith("MAG_") else "GTDB"
                x = float(r["f_unique_weighted"])
                w[src] += x
                n[src] += 1
                if src == "GTDB" and acc not in tax:
                    sys.exit("ERROR: no GTDB taxonomy for " + acc)
                phy[(src, tax[acc][1] if src == "GTDB" else "own MAGs")] += x
        pair, arm = d[lib][:2]
        pc = lambda x: round(100 * x, 4)
        tot.append([pair, lib, arm, d[lib][4], pc(w["GTDB"]), pc(w["MAG"]),
                    pc(1 - w["GTDB"] - w["MAG"]), n["GTDB"], n["MAG"]])
        rows += [[pair, lib, arm, *k, pc(v)] for k, v in sorted(phy.items(), key=lambda z: -z[1])]
    write(os.path.join(out, "sourmash_gather_per_library.tsv"),
          ["pair", "library", "arm", "reads_used", "pct_kmers_gtdb_r226", "pct_kmers_own_mags",
           "pct_kmers_unexplained", "n_gtdb_genomes", "n_own_mags"], tot)
    write(os.path.join(out, "sourmash_gather_phylum.tsv"),
          ["pair", "library", "arm", "source", "phylum", "pct_kmers"], rows)


if __name__ == "__main__":
    if len(sys.argv) != 4 or sys.argv[1] not in ("kaiju", "compare", "gather"):
        sys.exit(__doc__)
    {"kaiju": kaiju, "compare": compare, "gather": gather}[sys.argv[1]](sys.argv[2], sys.argv[3])
