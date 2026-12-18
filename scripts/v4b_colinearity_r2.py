#!/usr/bin/env python3
"""V4b: colinearity of vertebrate-panel contigs on the genome (completes V4).

V4 showed that each contig passing the vertebrate gate reaches >=50 % query
coverage on ONE genomic sequence. V4b checks that those alignments form ONE
colinear locus: HSPs on the same strand, in the same order on contig and
genome, within a compact genomic span. A chimera (two genomic pieces joined
by the assembler) would instead give out-of-order or opposite-strand blocks,
or blocks far apart on the chromosome.

Input hits: blastn outfmt
  '6 qseqid sseqid pident length qlen qstart qend sstart send sstrand slen evalue bitscore'
sseqid looks like  NC_xxxxx.1|species:Genus_species  (as in vert_nuc2).

Usage (HPC or local, Python 3 standard library only):
  python3 v4b_colinearity.py --hits v4b_hits.tsv --gated vert2_gated_contigs.tsv \
      --out-prefix v4b [--libs vertebrate_library_distribution.tsv]

Outputs: <prefix>_per_contig.tsv, <prefix>_summary.tsv
"""
import argparse
import csv
import sys
from collections import defaultdict

COLS = ("qseqid sseqid pident length qlen qstart qend sstart send sstrand "
        "slen evalue bitscore").split()
MIN_COV = 0.50       # same gate as vert_gate.py
SPAN_MAX = 3.0       # chain genomic span / contig length; generous for indels
Q_OVERLAP = 50       # bp of query overlap tolerated between chained HSPs
S_TOL = 50           # bp of subject back-step tolerated between chained HSPs
MAX_S_GAP = 50000    # max genomic gap between consecutive chained HSPs (bp)
COMPACT_GAP = 2000   # gap limit of the compact chain, tried first (v2, 2026-12-02):
                     # the coverage-maximising wide chain can pick a distant repeat
                     # copy although a compact local chain also passes the gate.


def species_of(sseqid):
    return sseqid.split("|species:")[-1] if "|species:" in sseqid else sseqid


def subject_of(sseqid):
    return sseqid.split("|species:")[0]


def merged_cov(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return sum(e - s + 1 for s, e in out)


def best_chain(hsps, strand, max_gap=MAX_S_GAP):
    """Max-query-length colinear chain among HSPs on one subject and strand.

    hsps: list of dicts with qs, qe, ss, se (ss <= se), length.
    Plus strand: genome position increases with contig position.
    Minus strand: genome position decreases with contig position.
    Returns (chain list, score) via O(n^2) DP; n is small per contig/subject.
    """
    h = sorted(hsps, key=lambda x: (x["qs"], x["qe"]))
    n = len(h)
    score = [x["qe"] - x["qs"] + 1 for x in h]
    prev = [-1] * n
    for j in range(n):
        for i in range(j):
            a, b = h[i], h[j]
            if b["qs"] < a["qe"] - Q_OVERLAP or b["qe"] <= a["qe"]:
                continue  # not advancing along the contig
            if strand == "plus":
                ok = b["ss"] >= a["se"] - S_TOL and b["ss"] - a["se"] <= max_gap
            else:
                ok = b["se"] <= a["ss"] + S_TOL and a["ss"] - b["se"] <= max_gap
            if not ok:
                continue
            gain = (b["qe"] - max(b["qs"], a["qe"] + 1) + 1)
            if score[i] + gain > score[j]:
                score[j] = score[i] + gain
                prev[j] = i
    if not n:
        return [], 0
    j = max(range(n), key=lambda k: score[k])
    best = score[j]
    chain = []
    while j != -1:
        chain.append(h[j])
        j = prev[j]
    return chain[::-1], best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--hits", required=True)
    ap.add_argument("--gated", required=True)
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--libs", help="optional sample -> incubation table")
    a = ap.parse_args()

    target = {}
    with open(a.gated, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["best_species"] != "NA" and float(r["cov_frac"]) >= MIN_COV:
                target[r["contig"]] = r

    cond = {}
    if a.libs:
        with open(a.libs, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                cond[r["sample"]] = r["incubation"]  # exact IDs (S24 != S241)

    # (contig) -> subject -> strand -> HSPs, restricted to the contig's best species
    hs = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    qlen, nrows = {}, 0
    with open(a.hits) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(COLS):
                continue
            d = dict(zip(COLS, f))
            c = d["qseqid"]
            if c not in target or species_of(d["sseqid"]) != target[c]["best_species"]:
                continue
            qs, qe = sorted((int(d["qstart"]), int(d["qend"])))
            ss, se = sorted((int(d["sstart"]), int(d["send"])))
            strand = d["sstrand"] if d["sstrand"] in ("plus", "minus") else (
                "plus" if int(d["sstart"]) <= int(d["send"]) else "minus")
            hs[c][subject_of(d["sseqid"])][strand].append(
                {"qs": qs, "qe": qe, "ss": ss, "se": se})
            qlen[c] = int(d["qlen"])
            nrows += 1

    rows = []
    for c, r in sorted(target.items()):
        ql = qlen.get(c, 0)
        best = None   # wide chain: (chain_cov, subject, strand, chain)
        cbest = None  # compact chain (gaps <= COMPACT_GAP), smallest span among passing
        union_best = 0.0
        for subj, by_strand in hs.get(c, {}).items():
            all_iv = [[x["qs"], x["qe"]] for v in by_strand.values() for x in v]
            if ql:
                union_best = max(union_best, merged_cov(all_iv) / ql)
            for strand, v in by_strand.items():
                chain, _ = best_chain(v, strand)
                cov = merged_cov([[x["qs"], x["qe"]] for x in chain]) / ql if ql else 0
                if best is None or cov > best[0]:
                    best = (cov, subj, strand, chain)
                cch, _ = best_chain(v, strand, COMPACT_GAP)
                if cch and ql:
                    ccov = merged_cov([[x["qs"], x["qe"]] for x in cch]) / ql
                    cspan = max(x["se"] for x in cch) - min(x["ss"] for x in cch) + 1
                    key = (ccov >= MIN_COV and cspan <= SPAN_MAX * ql, ccov)
                    if cbest is None or key > cbest[0]:
                        cbest = (key, ccov, cspan, subj, strand, cch)
        compact_cov = round(cbest[1], 4) if cbest else 0.0
        compact_ratio = round(cbest[2] / ql, 3) if cbest and ql else "NA"
        if best is None or not ql:
            status, cov, subj, strand, chain = "no_hsps_found", 0.0, "NA", "NA", []
        elif cbest is not None and cbest[0][0]:
            _, cov, _, subj, strand, chain = cbest
            status = "colinear_locus"
        else:
            cov, subj, strand, chain = best
            span = max(x["se"] for x in chain) - min(x["ss"] for x in chain) + 1
            if cov >= MIN_COV and span <= SPAN_MAX * ql:
                status = "colinear_locus"
            elif cov >= MIN_COV:
                status = "colinear_but_spread"
            elif union_best >= MIN_COV:
                status = "rearranged_or_split"  # passes only with out-of-order/strand blocks
            else:
                status = "below_gate"
        span = (max(x["se"] for x in chain) - min(x["ss"] for x in chain) + 1) if chain else 0
        rows.append({
            "contig": c, "group": r["group"], "sample": r["sample"],
            "condition": cond.get(r["sample"], "NA"), "qlen": ql,
            "best_species": r["best_species"], "subject": subj, "strand": strand,
            "union_cov_best_subject": round(union_best, 4),
            "chain_cov": round(cov, 4), "chain_n_hsps": len(chain),
            "chain_genomic_span_bp": span,
            "span_to_contig_ratio": round(span / ql, 3) if ql else "NA",
            "compact_chain_cov": compact_cov,
            "compact_span_to_contig_ratio": compact_ratio,
            "status": status,
        })

    with open(a.out_prefix + "_per_contig.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    statuses = ["colinear_locus", "colinear_but_spread", "rearranged_or_split",
                "below_gate", "no_hsps_found"]
    keys = [("ALL", "ALL")] + [("group", g) for g in sorted({x["group"] for x in rows})]
    if cond:
        keys += [("Chordata_condition", k) for k in ("long", "short")]
    with open(a.out_prefix + "_summary.tsv", "w", newline="") as fh:
        fh.write("stratum\tlevel\tn\t" + "\t".join(statuses) + "\tpct_colinear_locus\n")
        for kind, lev in keys:
            if kind == "ALL":
                sub = rows
            elif kind == "group":
                sub = [x for x in rows if x["group"] == lev]
            else:
                sub = [x for x in rows if x["group"] == "Chordata" and x["condition"] == lev]
            n = len(sub)
            cnt = [sum(1 for x in sub if x["status"] == s) for s in statuses]
            pct = round(100.0 * cnt[0] / n, 1) if n else "NA"
            fh.write("%s\t%s\t%d\t%s\t%s\n" % (kind, lev, n, "\t".join(map(str, cnt)), pct))

    sys.stderr.write("HSP rows used: %d; target contigs: %d\n" % (nrows, len(target)))
    with open(a.out_prefix + "_summary.tsv") as fh:
        sys.stdout.write(fh.read())


if __name__ == "__main__":
    main()
