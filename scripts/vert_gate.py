#!/usr/bin/env python3
"""Coverage + identity gate for blastn hits against the curated vertebrate DB.

Third front end for the gate used in tier3_identity_gate.py (PAF, BAM, now
blastn tabular). Coverage is summed over non-overlapping query intervals per
(contig, species) rather than taken from one HSP: a genuinely homologous
contig aligns in blocks, so single-HSP coverage understates it badly.
"""
import sys, csv
from collections import defaultdict

COLS = "qseqid sseqid pident length qlen qstart qend qcovs qcovhsp evalue bitscore".split()
MIN_COV, SPECIES_ID, GENUS_ID = 0.50, 90.0, 70.0
GROUPS = ["Chordata", "Streptophyta", "Fungi", "Eukaryota_other"]

def merged_len(iv):
    iv.sort()
    out = []
    for s, e in iv:
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return sum(e - s + 1 for s, e in out)

def species_of(sseqid):
    return sseqid.split("|species:")[-1] if "|species:" in sseqid else sseqid

def gate(cov, ident):
    if cov < MIN_COV:
        return "reject", "none"
    if ident >= SPECIES_ID:
        return "accept", "species"
    if ident >= GENUS_ID:
        return "accept_coarse", "genus_or_family"
    return "reject", "none"

def median(xs):
    xs = sorted(xs)
    n = len(xs)
    if not n:
        return float("nan")
    return xs[n // 2] if n % 2 else (xs[n // 2 - 1] + xs[n // 2]) / 2.0

def load_meta(path):
    meta = {}
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            meta[row["contig"]] = row
    return meta

def load_hits(path):
    iv = defaultdict(list)
    wnum = defaultdict(float)
    wden = defaultdict(int)
    bestid = defaultdict(float)
    qlen = {}
    n = 0
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(COLS):
                continue
            d = dict(zip(COLS, f))
            c = d["qseqid"]
            sp = species_of(d["sseqid"])
            qs, qe = int(d["qstart"]), int(d["qend"])
            if qs > qe:
                qs, qe = qe, qs
            k = (c, sp)
            iv[k].append([qs, qe])
            L = int(d["length"])
            p = float(d["pident"])
            wnum[k] += p * L
            wden[k] += L
            if p > bestid[k]:
                bestid[k] = p
            qlen[c] = int(d["qlen"])
            n += 1
    return iv, wnum, wden, bestid, qlen, n

def main(hits_path, meta_path, out_pairs, out_contigs, out_summary):
    meta = load_meta(meta_path)
    iv, wnum, wden, bestid, qlen, nrows = load_hits(hits_path)
    sys.stderr.write("rows read: %d\n" % nrows)

    best_per_contig = {}
    with open(out_pairs, "w") as fh:
        fh.write("contig\tgroup\tspecies\tqlen\tcov_bp\tcov_frac\t"
                 "wmean_identity\tbest_hsp_identity\tverdict\treport_at\n")
        for (c, sp), ivs in sorted(iv.items()):
            cov_bp = merged_len(ivs)
            ql = qlen.get(c, 0) or 1
            cov = cov_bp / float(ql)
            wid = wnum[(c, sp)] / wden[(c, sp)] if wden[(c, sp)] else 0.0
            verdict, rank = gate(cov, wid)
            grp = meta.get(c, {}).get("group", "NA")
            fh.write("%s\t%s\t%s\t%d\t%d\t%.4f\t%.2f\t%.2f\t%s\t%s\n"
                     % (c, grp, sp, ql, cov_bp, cov, wid, bestid[(c, sp)], verdict, rank))
            prev = best_per_contig.get(c)
            key = (cov >= MIN_COV, wid)
            if prev is None or key > prev[0]:
                best_per_contig[c] = (key, sp, cov, wid, verdict, rank)

    with open(out_contigs, "w") as fh:
        fh.write("contig\tgroup\tsample\tmedian_protein_pident\tbest_species\t"
                 "cov_frac\twmean_identity\tverdict\treport_at\n")
        for c, row in sorted(meta.items()):
            b = best_per_contig.get(c)
            if b is None:
                fh.write("%s\t%s\t%s\t%s\tNA\t0.0000\tNA\tno_hit\tnone\n"
                         % (c, row.get("group", "NA"), row.get("sample", "NA"),
                            row.get("median_protein_pident", "NA")))
            else:
                _, sp, cov, wid, verdict, rank = b
                fh.write("%s\t%s\t%s\t%s\t%s\t%.4f\t%.2f\t%s\t%s\n"
                         % (c, row.get("group", "NA"), row.get("sample", "NA"),
                            row.get("median_protein_pident", "NA"), sp, cov, wid,
                            verdict, rank))

    with open(out_summary, "w") as fh:
        fh.write("group\tn_contigs\tn_any_hit\tn_cov_pass\tn_accept_species\t"
                 "n_accept_coarse\tpct_any_hit\tpct_cov_pass\tmedian_cov_frac\t"
                 "median_identity_cov_pass\n")
        for g in GROUPS:
            cs = [c for c, r in meta.items() if r.get("group") == g]
            n = len(cs)
            hit = [c for c in cs if c in best_per_contig]
            passing = [c for c in hit if best_per_contig[c][2] >= MIN_COV]
            sp_ok = [c for c in passing if best_per_contig[c][4] == "accept"]
            co_ok = [c for c in passing if best_per_contig[c][4] == "accept_coarse"]
            covs = [best_per_contig[c][2] for c in hit]
            ids = [best_per_contig[c][3] for c in passing]
            fh.write("%s\t%d\t%d\t%d\t%d\t%d\t%.1f\t%.1f\t%.4f\t%.2f\n"
                     % (g, n, len(hit), len(passing), len(sp_ok), len(co_ok),
                        100.0 * len(hit) / n if n else 0.0,
                        100.0 * len(passing) / n if n else 0.0,
                        median(covs) if covs else 0.0,
                        median(ids) if ids else float("nan")))

if __name__ == "__main__":
    main(*sys.argv[1:6])
