#!/usr/bin/env python3
"""Phase 7 / D39 (2026-12-07, Claude Opus 5.5; stdlib only). Best-locus identity for the vertebrate panel.

Why: vert_gate.py sums query coverage over ALL HSPs of a species (any chromosome, any locus) and averages identity
over all of them. Repeats and paralogues therefore (a) can lift coverage over the 50 % gate and (b) pull the
averaged identity down. Here each contig is scored on ONE locus: the HSPs on one subject sequence that lie within
qlen + 10 kb of each other, choosing the locus with the highest summed bitscore. Coverage and length-weighted
identity are computed on that locus only, and the same gate as vert_gate.py is applied (cov >= 0.50; identity
>= 90 % species, >= 70 % genus/family, otherwise reject).

Usage: p7_D39_best_locus.py <hits13.tsv> <query_meta.tsv> <old_gated_contigs.tsv> <query.fa> <run_label> <out.tsv>
  hits13: blastn outfmt '6 qseqid sseqid pident length qlen qstart qend qcovs qcovhsp evalue bitscore sstart send'
  query.fa: the query fasta as searched (soft-masked = lower case) -> masked fraction per contig
Writes one row per contig in the meta table (all groups); the summary lines go to stdout.
"""
import csv, sys
from collections import defaultdict

MIN_COV, SPECIES_ID, GENUS_ID, PAD = 0.50, 90.0, 70.0, 10000


def species_of(s):
    return s.split("|species:")[-1] if "|species:" in s else s


def merged_len(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return sum(e - s + 1 for s, e in out)


def gate(cov, ident):
    if cov < MIN_COV:
        return "reject"
    return "accept" if ident >= SPECIES_ID else ("accept_coarse" if ident >= GENUS_ID else "reject")


def masked_fraction(fa):
    frac, name, n, low = {}, None, 0, 0
    for line in open(fa):
        if line.startswith(">"):
            if name is not None:
                frac[name] = low / n if n else 0.0
            name, n, low = line[1:].split()[0], 0, 0
        else:
            s = line.strip()
            n += len(s)
            low += sum(1 for ch in s if ch.islower() or ch in "nN")
    if name is not None:
        frac[name] = low / n if n else 0.0
    return frac


def main(hits, meta_p, old_p, fa, label, out):
    meta = {r["contig"]: r for r in csv.DictReader(open(meta_p), delimiter="\t")}
    old = {r["contig"]: r for r in csv.DictReader(open(old_p), delimiter="\t")}
    mfrac = masked_fraction(fa)
    by = defaultdict(list)          # (contig, sseqid) -> hsps
    qlen = {}
    for line in open(hits):
        f = line.rstrip("\n").split("\t")
        if len(f) < 13:
            continue
        c, ss = f[0], f[1]
        qs, qe = sorted((int(f[5]), int(f[6])))
        s0, s1 = sorted((int(f[11]), int(f[12])))
        by[(c, ss)].append((s0, s1, qs, qe, float(f[2]), int(f[3]), float(f[10])))
        qlen[c] = int(f[4])
    best = {}
    for (c, ss), h in by.items():
        h.sort()
        ql = qlen[c]
        clusters, cur, end = [], [], None
        for x in h:
            if cur and x[0] > end + ql + PAD:
                clusters.append(cur); cur = []
            cur.append(x)
            end = x[1] if len(cur) == 1 else max(end, x[1])
        clusters.append(cur)
        for cl in clusters:
            bits = sum(x[6] for x in cl)
            cov = merged_len([[x[2], x[3]] for x in cl]) / float(ql or 1)
            L = sum(x[5] for x in cl)
            wid = sum(x[4] * x[5] for x in cl) / L if L else 0.0
            bh = max(cl, key=lambda x: x[6])
            rec = (bits, ss, cov, wid, bh[4], bh[5], len(cl), min(x[0] for x in cl), max(x[1] for x in cl))
            if c not in best or rec[0] > best[c][0]:
                best[c] = rec
    cols = ["run", "contig", "group", "sample", "masked_frac", "old_best_species", "old_cov_frac",
            "old_wmean_identity", "old_verdict", "locus_species", "locus_subject", "locus_start", "locus_end",
            "locus_n_hsp", "locus_cov_frac", "locus_identity", "locus_best_hsp_identity", "locus_best_hsp_len",
            "locus_verdict"]
    tally = defaultdict(lambda: defaultdict(int))
    with open(out, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for c, m in sorted(meta.items()):
            o = old.get(c, {})
            b = best.get(c)
            if b:
                bits, ss, cov, wid, bid, blen, nh, l0, l1 = b
                v = gate(cov, wid)
                vals = [species_of(ss), ss, l0, l1, nh, "%.4f" % cov, "%.2f" % wid, "%.2f" % bid, blen, v]
            else:
                v = "no_hit"
                vals = ["NA"] * 9 + [v]
            fh.write("\t".join(map(str, [label, c, m.get("group", "NA"), m.get("sample", "NA"),
                                         "%.4f" % mfrac.get(c, float("nan")), o.get("best_species", "NA"),
                                         o.get("cov_frac", "NA"), o.get("wmean_identity", "NA"),
                                         o.get("verdict", "NA")] + vals)) + "\n")
            if m.get("group") == "Chordata":
                tally[(o.get("verdict", "NA"))][v] += 1
    print("[%s] Chordata contigs: old verdict -> best-locus verdict" % label)
    for ov in sorted(tally):
        print("  %-14s %s" % (ov, dict(tally[ov])))


if __name__ == "__main__":
    main(*sys.argv[1:7])
