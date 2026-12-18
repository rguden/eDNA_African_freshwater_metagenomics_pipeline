#!/usr/bin/env python3
"""Per-ORF protein identity by assigned taxon group, from CAT's retained DIAMOND output.

The SeqIDist test (Curto et al. 2025) applied to protein alignments: for each taxon,
look at the distribution of identities of its best hits. Genuine presence piles up at
high identity; reference-gap artefacts peak lower, because the reads only match the
conserved fraction of a relative's proteome.

Usage: orf_identity.py --cat-dir OUTPUT_DIR/cat_contigs --out-dir OUTPUT_DIR/catalogue/seqidist

Inputs  <cat-dir>/<S>/<S>.contig2classification.txt   contig -> lineage (taxids)
        <cat-dir>/<S>/<S>.alignment.diamond           outfmt 6, pident in field 3
Outputs <out-dir>/orf_identity_long.tsv.gz            best hit per ORF, by group
        <out-dir>/contig_identity_summary.tsv         per-contig summary
Standard library only.
"""
import argparse
import glob
import gzip
import os
import random
from collections import defaultdict

# taxid -> group label. Checked against the lineage field, which is a ;-separated taxid path.
GROUPS = [("7711", "Chordata"),
          ("35493", "Streptophyta"),
          ("4751", "Fungi"),
          ("33090", "Viridiplantae_other"),
          ("2", "Bacteria")]
EUK = "2759"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cat-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--bacteria-keep", type=float, default=0.02,
                    help="fraction of bacterial ORFs kept (they dominate by volume); default 0.02")
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()

    os.makedirs(a.out_dir, exist_ok=True)
    random.seed(a.seed)
    samples = sorted(os.path.basename(os.path.dirname(p))
                     for p in glob.glob(os.path.join(a.cat_dir, "*", "*.contig2classification.txt")))
    print("samples:", len(samples), flush=True)
    if not samples:
        raise SystemExit("ERROR: no CAT contig2classification files under " + a.cat_dir)

    long_path = os.path.join(a.out_dir, "orf_identity_long.tsv.gz")
    sum_path = os.path.join(a.out_dir, "contig_identity_summary.tsv")
    totals = defaultdict(int)
    with gzip.open(long_path + ".part", "wt") as long_fh, open(sum_path + ".part", "w") as sum_fh:
        long_fh.write("sample\tgroup\tcontig\torf\tpident\tbitscore\talen\n")
        sum_fh.write("sample\tgroup\tcontig\tn_orfs\tmedian_pident\tmax_pident\tfrac_ge70\tfrac_ge90\n")
        for si, s in enumerate(samples, 1):
            cls = os.path.join(a.cat_dir, s, "%s.contig2classification.txt" % s)
            dmd = os.path.join(a.cat_dir, s, "%s.alignment.diamond" % s)
            if not (os.path.exists(cls) and os.path.exists(dmd)):
                print("  skip %s (missing input)" % s, flush=True)
                continue

            contig_group = {}
            with open(cls) as fh:
                for line in fh:
                    if line.startswith("#"):
                        continue
                    f = line.rstrip("\n").split("\t")
                    if len(f) < 4:
                        continue
                    lin = set(f[3].split(";"))
                    if EUK not in lin and "2" not in lin:
                        continue
                    g = None
                    for taxid, label in GROUPS:
                        if taxid in lin:
                            g = label
                            break
                    if g is None and EUK in lin:
                        g = "Eukaryota_other"
                    if g:
                        contig_group[f[0]] = g

            # best hit per ORF, streaming
            best = {}
            with open(dmd) as fh:
                for line in fh:
                    f = line.split("\t")
                    if len(f) < 12:
                        continue
                    orf = f[0]
                    c = orf.rsplit("_", 1)[0]
                    g = contig_group.get(c)
                    if g is None:
                        continue
                    if g == "Bacteria" and random.random() > a.bacteria_keep:
                        continue
                    bs = float(f[11])
                    prev = best.get(orf)
                    if prev is None or bs > prev[0]:
                        best[orf] = (bs, float(f[2]), int(f[3]), c, g)

            per_contig = defaultdict(list)
            for orf, (bs, pid, alen, c, g) in best.items():
                long_fh.write("%s\t%s\t%s\t%s\t%.1f\t%.1f\t%d\n" % (s, g, c, orf, pid, bs, alen))
                per_contig[(c, g)].append(pid)
                totals[g] += 1

            for (c, g), vals in per_contig.items():
                vals.sort()
                n = len(vals)
                med = vals[n // 2] if n % 2 else (vals[n // 2 - 1] + vals[n // 2]) / 2
                sum_fh.write("%s\t%s\t%s\t%d\t%.1f\t%.1f\t%.3f\t%.3f\n" % (
                    s, g, c, n, med, vals[-1],
                    sum(1 for v in vals if v >= 70) / n,
                    sum(1 for v in vals if v >= 90) / n))
            print("  [%2d/%d] %-6s contigs=%d ORFs=%d" % (si, len(samples), s, len(contig_group), len(best)),
                  flush=True)

    os.replace(long_path + ".part", long_path)
    os.replace(sum_path + ".part", sum_path)
    print("\nbest-hit ORFs written by group:")
    for g, n in sorted(totals.items(), key=lambda x: -x[1]):
        print("  %-20s %d" % (g, n))
    print("\nwrote ->", a.out_dir)


if __name__ == "__main__":
    main()
