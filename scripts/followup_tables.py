#!/usr/bin/env python3
"""Small helpers for the follow-up steps of the pipeline. Standard library only.

  fastp-pairs          read pairs kept by fastp (after_filtering.total_reads / 2) from its JSON report
  depth-match-summary  depth_matched/<pair>/<lib>/{quast/report.txt,counts.tsv} -> one row per library
  mag-catalogue        CheckM classes + GTDB-Tk taxonomy -> mag_catalogue_full.tsv, genome list for dRep
  select-query         contigs of chosen taxon groups (from orf_identity.py) -> query FASTA + meta table
  merge-masks          dustmasker + RepeatMasker soft masks -> one soft-masked FASTA
  mito-best-hits       blastn hits of mitochondrial contigs vs MIDORI2 markers -> best hit per contig
  v4b-summary          adds the non-human Chordata row to the colinearity summary; standard/reduced labels
  v4b-annotate         joins reference assembly level and source from the panel audit

Library IDs are matched exactly (S24 is not S241).
"""
import argparse
import collections
import csv
import glob
import os
import re
import sys

csv.field_size_limit(10 ** 9)


def write_tsv(path, header, rows):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    tmp = path + ".part"
    with open(tmp, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)
    os.replace(tmp, path)
    print("wrote %s (%d rows)" % (path, len(rows)))


def fasta(path):
    name, seq = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            elif line:
                seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)


# --------------------------------------------------------------------------- depth-matched
def fastp_pairs(a):
    import json
    with open(a.json) as fh:
        n = json.load(fh)["summary"]["after_filtering"]["total_reads"]
    if n % 2:
        sys.exit("ERROR: odd read count in " + a.json)
    print(n // 2)


def depth_match_summary(a):
    from assembly_tables import parse_quast_report   # same folder
    rows = []
    for pair_dir in sorted(glob.glob(os.path.join(a.dir, "*"))):
        if not os.path.isdir(pair_dir):
            continue
        pair = os.path.basename(pair_dir)
        counts = os.path.join(pair_dir, "counts.tsv")
        info = {}
        if os.path.isfile(counts):
            with open(counts) as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    info[r["library"]] = r
        for lib_dir in sorted(glob.glob(os.path.join(pair_dir, "*"))):
            lib = os.path.basename(lib_dir)
            rep = os.path.join(lib_dir, "quast", "report.txt")
            if not os.path.isdir(lib_dir) or not os.path.isfile(rep):
                continue
            q = parse_quast_report(rep)
            i = info.get(lib, {})
            rows.append([pair, lib, i.get("arm", "NA"), i.get("pairs_before", "NA"), i.get("pairs_after", "NA"),
                         q["n_contigs"], q["total_length"], q["N50"], q["GC"]])
    if not rows:
        sys.exit("ERROR: no depth-matched QUAST reports under " + a.dir)
    write_tsv(a.out, ["pair", "library", "arm", "read_pairs_before", "read_pairs_after",
                      "n_contigs_ge1000", "total_length_ge1000", "N50", "GC"], rows)


# --------------------------------------------------------------------------- MAG catalogue
GTDB_RANKS = ["domain", "phylum", "class", "order", "family", "genus", "species"]


def mag_catalogue(a):
    qual = {}
    with open(a.checkm_summary, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            qual["%s_%s" % (r["Sample"], r["Bin"])] = r
    paths = {}
    for cat in ("HQ", "MQ", "LQ"):
        for p in glob.glob(os.path.join(a.checkm_dir, cat, "*.fa")):
            paths[os.path.basename(p)[:-3]] = p
    tax = {}
    for p in glob.glob(os.path.join(a.gtdbtk_dir, "*", "**", "gtdbtk.*.summary.tsv"), recursive=True):
        with open(p, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                g = r["user_genome"]
                for suf in ("_HQ", "_MQ", "_LQ", "_quality"):
                    if g.endswith(suf):
                        g = g[:-len(suf)]
                        break
                tax[g] = r
    print("checkm rows: %d | genome files: %d | gtdbtk genomes: %d" % (len(qual), len(paths), len(tax)))
    rows = []
    for g, q in sorted(qual.items()):
        t = tax.get(g) or {}
        lin = (t.get("classification", "").split(";") if t else [])
        lin += [""] * (7 - len(lin))
        deepest = next((GTDB_RANKS[i] for i in range(6, -1, -1) if lin[i] and not lin[i].endswith("__")), "")
        rows.append([g, q["Sample"], q["Bin"], q.get("Completeness", ""), q.get("Contamination", ""),
                     q.get("Category", "")] + lin[:7] +
                    [deepest, t.get("closest_genome_ani", ""), t.get("msa_percent", ""), t.get("red_value", ""),
                     t.get("warnings", ""), paths.get(g, "")])
    os.makedirs(a.out_dir, exist_ok=True)
    write_tsv(os.path.join(a.out_dir, "mag_catalogue_full.tsv"),
              ["genome", "sample", "bin", "completeness", "contamination", "category"] + GTDB_RANKS[:2] +
              ["klass"] + GTDB_RANKS[3:] +
              ["deepest_rank", "closest_ani", "msa_percent", "red_value", "warnings", "path"], rows)
    mq = [r for r in rows if r[5] in ("HQ", "MQ") and r[-1]]
    with open(os.path.join(a.out_dir, "genome_paths_mqplus.txt"), "w") as fh:
        fh.writelines(r[-1] + "\n" for r in mq)
    write_tsv(os.path.join(a.out_dir, "galah_quality.tsv"),
              ["Name", "Completeness", "Contamination"], [[os.path.basename(r[-1]), r[3], r[4]] for r in mq])
    # dRep --genomeInfo wants a CSV with these exact columns
    with open(os.path.join(a.out_dir, "drep_genome_info.csv"), "w", newline="") as fh:
        fh.write("genome,completeness,contamination\n")
        fh.writelines("%s,%s,%s\n" % (os.path.basename(r[-1]), r[3], r[4]) for r in mq)
    print("HQ+MQ genomes with a file (dereplication input): %d" % len(mq))
    print("by category:", dict(collections.Counter(r[5] for r in rows)))


# --------------------------------------------------------------------------- query contigs
def select_query(a):
    want = {}
    for item in a.groups.split(","):
        g, _, n = item.partition(":")
        want[g.strip()] = int(n) if n.strip() else 10 ** 12
    sel = collections.defaultdict(list)
    with open(a.identity, newline="") as fh:
        rows = sorted(csv.DictReader(fh, delimiter="\t"), key=lambda r: -float(r["median_pident"]))
    for r in rows:
        g = r["group"]
        if g in want and len(sel[g]) < want[g]:
            sel[g].append((r["sample"], r["contig"], r["median_pident"], r["n_orfs"]))
    for g in want:
        print("%-18s %d contigs" % (g, len(sel[g])))
    bysample = collections.defaultdict(dict)
    for g, v in sel.items():
        for s, c, med, n in v:
            bysample[s][c] = (g, med, n)
    os.makedirs(os.path.dirname(os.path.abspath(a.out_fasta)), exist_ok=True)
    n_out, meta = 0, []
    with open(a.out_fasta + ".part", "w") as out:
        for s, wanted in sorted(bysample.items()):
            fa = os.path.join(a.contig_dir, s, a.contig_file)
            if not os.path.isfile(fa):
                print("WARNING: no contig file for %s (%s)" % (s, fa), file=sys.stderr)
                continue
            for name, seq in fasta(fa):
                if name in wanted:
                    g, med, n = wanted[name]
                    out.write(">%s\n%s\n" % (name, "\n".join(seq[i:i + 80] for i in range(0, len(seq), 80))))
                    meta.append([name, g, s, med, n])
                    n_out += 1
    os.replace(a.out_fasta + ".part", a.out_fasta)
    write_tsv(a.out_meta, ["contig", "group", "sample", "median_protein_pident", "n_orfs"], meta)
    print("contigs written: %d" % n_out)
    if n_out == 0:
        sys.exit("ERROR: no query contig selected")


# --------------------------------------------------------------------------- masks
def merge_masks(a):
    order = [k for k, _ in fasta(a.dust)]
    x = dict(fasta(a.dust))
    y = dict(fasta(a.repeatmasker)) if a.repeatmasker else {k: v.upper() for k, v in x.items()}
    if set(x) != set(y):
        sys.exit("ERROR: contig IDs differ between dustmasker and RepeatMasker output")
    tot = du = rm = mg = 0
    with open(a.out + ".part", "w") as f:
        for k in order:
            s1, s2 = x[k], y[k]
            if len(s1) != len(s2):
                sys.exit("ERROR: length differs for " + k)
            s = "".join(c.lower() if (c.islower() or e.islower()) else c.upper() for c, e in zip(s1, s2))
            tot += len(s); du += sum(c.islower() for c in s1); rm += sum(e.islower() for e in s2)
            mg += sum(c.islower() for c in s)
            f.write(">" + k + "\n" + "\n".join(s[i:i + 80] for i in range(0, len(s), 80)) + "\n")
    os.replace(a.out + ".part", a.out)
    print("masked bases: dust %d, RepeatMasker %d, merged %d of %d (%.2f %%)"
          % (du, rm, mg, tot, 100.0 * mg / max(tot, 1)))


# --------------------------------------------------------------------------- mito markers
def mito_best_hits(a):
    # outfmt: qseqid sseqid pident length qlen evalue bitscore stitle
    best = {}
    with open(a.hits) as fh:
        for line in fh:
            x = line.rstrip("\n").split("\t")
            if len(x) < 7 or int(x[3]) < a.min_length:
                continue
            bs = float(x[6])
            if x[0] not in best or bs > float(best[x[0]][6]):
                best[x[0]] = x
    rows = []
    for q, x in sorted(best.items()):
        title = x[7] if len(x) > 7 else x[1]
        marker = next((m for m in ("CO1", "srRNA", "lrRNA") if m.lower() in (x[1] + " " + title).lower()), "NA")
        rows.append([a.sample, q, x[1], marker, x[2], x[3], x[4], x[5], x[6], title])
    write_tsv(a.out, ["sample", "contig", "subject", "marker", "pident", "aln_length", "contig_length",
                      "evalue", "bitscore", "subject_title"], rows)


# --------------------------------------------------------------------------- V4b
def v4b_summary(a):
    with open(a.per_contig, newline="") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t")
                if r["group"] == "Chordata" and r["best_species"] != "Homo_sapiens"]
    st = ["colinear_locus", "colinear_but_spread", "rearranged_or_split", "below_gate", "no_hsps_found"]
    c = [sum(1 for r in rows if r["status"] == s) for s in st]
    n = len(rows)
    with open(a.summary, newline="") as fh:
        lines = [l.rstrip("\n").split("\t") for l in fh if l.strip()]
    lines.append(["Chordata_nonhuman", "ALL", str(n)] + [str(v) for v in c] +
                 [str(round(100.0 * c[0] / n, 1)) if n else "NA"])
    named = [lines[0]]
    for l in lines[1:]:
        if l and l[0] == "Chordata_condition" and len(l) > 1:
            l = [l[0], {"long": "standard", "short": "reduced"}.get(l[1], l[1])] + l[2:]
        named.append(l)
    write_tsv(a.out, named[0], named[1:])


def v4b_annotate(a):
    def key(s):
        return s.strip().replace("_", " ").lower()
    lvl = {}
    with open(a.audit, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            lvl[key(r["species"])] = (r.get("assembly_level", "NA"), r.get("source", "NA"),
                                      r.get("accession", "NA"), r.get("in_v2", "NA"))
    with open(a.per_contig, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows:
        sys.exit("ERROR: empty per-contig table")
    cols = list(rows[0].keys()) + ["ref_assembly_level", "ref_source", "ref_accession", "ref_in_previous_panel"]
    miss, out = 0, []
    for r in rows:
        v = lvl.get(key(r["best_species"]), ("NA",) * 4)
        if v[0] == "NA" and r["best_species"] != "NA":
            miss += 1
        out.append([r[c] for c in rows[0].keys()] + list(v))
    if miss == len(rows):
        sys.exit("ERROR: no best_species matched the audit; the join key is wrong")
    write_tsv(a.out, cols, out)
    print("best_species not in audit: %d" % miss)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("fastp-pairs"); p.add_argument("--json", required=True)
    p = sub.add_parser("depth-match-summary"); p.add_argument("--dir", required=True); p.add_argument("--out", required=True)
    p = sub.add_parser("mag-catalogue")
    for x in ("checkm-summary", "checkm-dir", "gtdbtk-dir", "out-dir"):
        p.add_argument("--" + x, required=True)
    p = sub.add_parser("select-query")
    p.add_argument("--identity", required=True, help="contig_identity_summary.tsv from orf_identity.py")
    p.add_argument("--groups", default="Chordata,Streptophyta:400,Eukaryota_other:400,Fungi:400",
                   help="group[:max contigs],...; no number = all contigs of that group")
    p.add_argument("--contig-dir", required=True, help="folder with <sample>/<contig-file>")
    p.add_argument("--contig-file", default="euk_clean.fa")
    p.add_argument("--out-fasta", required=True); p.add_argument("--out-meta", required=True)
    p = sub.add_parser("merge-masks")
    p.add_argument("--dust", required=True); p.add_argument("--repeatmasker"); p.add_argument("--out", required=True)
    p = sub.add_parser("mito-best-hits")
    p.add_argument("--hits", required=True); p.add_argument("--sample", required=True)
    p.add_argument("--min-length", type=int, default=200); p.add_argument("--out", required=True)
    p = sub.add_parser("v4b-summary")
    p.add_argument("--per-contig", required=True); p.add_argument("--summary", required=True)
    p.add_argument("--out", required=True)
    p = sub.add_parser("v4b-annotate")
    p.add_argument("--per-contig", required=True); p.add_argument("--audit", required=True)
    p.add_argument("--out", required=True)
    a = ap.parse_args()
    {"fastp-pairs": fastp_pairs, "depth-match-summary": depth_match_summary, "mag-catalogue": mag_catalogue, "select-query": select_query,
     "merge-masks": merge_masks, "mito-best-hits": mito_best_hits, "v4b-summary": v4b_summary,
     "v4b-annotate": v4b_annotate}[a.cmd](a)


if __name__ == "__main__":
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    main()
