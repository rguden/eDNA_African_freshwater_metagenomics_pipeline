#!/usr/bin/env python3
"""Summary tables for assemblies, bins and contig taxonomy. Standard library only.

Replaces the inline awk of these pipeline steps and keeps their output files and columns:

  quast-summary      quast/<sample>/report.txt            -> quast/quast_summary.tsv
  busco-classify     busco/<sample>_<bin>/short_summary.* -> busco_classified/busco_summary.tsv (+ HQ/MQ/LQ bins)
  busco-per-sample   busco_classified/busco_summary.tsv   -> busco_classified/busco_summary_per_sample.tsv
  quast-busco-merge  both tables above                    -> quast/quast_busco_merged.tsv
  taxon-abundance    cat_contigs_summary + coverage_coverm -> cat_contigs_summary/taxon_abundance_<LEVEL>.tsv

Changes from the awk versions: the metadata path is an argument (it was hard-coded in quast_summary);
BUSCO folders are split into sample and bin by matching the existing reMAG sample folders, so sample
IDs that contain '_' work; the QUAST/BUSCO merge no longer writes temporary files into the current
directory; outputs are written to a temporary file first and then moved into place.
"""
import argparse
import csv
import glob
import os
import re
import shutil
import sys
import tempfile

RANKS = ["superkingdom", "kingdom", "phylum", "class", "order", "family", "genus", "species"]


def write_rows(path, header, rows):
    d = os.path.dirname(os.path.abspath(path))
    os.makedirs(d, exist_ok=True)
    fd, tmp = tempfile.mkstemp(prefix="." + os.path.basename(path) + ".", dir=d)
    with os.fdopen(fd, "w", newline="") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    os.replace(tmp, path)
    print("wrote %s (%d rows)" % (path, len(rows)))


def read_metadata(path):
    meta = {}
    if not path or not os.path.isfile(path):
        print("WARNING: metadata not found (%s); sample_code and incubation will be NA" % path, file=sys.stderr)
        return meta
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            s = (r.get("sample") or r.get("GC_code") or "").strip()
            if s:
                meta[s] = (r.get("sample_code") or "NA", r.get("incubation") or "NA")
    return meta


# --------------------------------------------------------------------------- QUAST
def parse_quast_report(path):
    want = {"n_contigs": re.compile(r"^# contigs \(>= 0 bp\)\s"),
            "total_length": re.compile(r"^Total length \(>= 0 bp\)\s"),
            "N50": re.compile(r"^N50\s"),
            "GC": re.compile(r"^GC \(%\)\s")}
    got = dict.fromkeys(want, "NA")
    with open(path) as fh:
        for line in fh:
            for k, rx in want.items():
                if got[k] == "NA" and rx.search(line):
                    f = line.split()
                    if f:
                        got[k] = f[-1]
    return got


def quast_summary(a):
    meta = read_metadata(a.metadata)
    rows = []
    for rep in sorted(glob.glob(os.path.join(a.quast_dir, "*", "report.txt"))):
        s = os.path.basename(os.path.dirname(rep))
        q = parse_quast_report(rep)
        code, inc = meta.get(s, ("NA", "NA"))
        rows.append([s, code, inc, q["n_contigs"], q["total_length"], q["N50"], q["GC"]])
    if not rows:
        sys.exit("ERROR: no QUAST reports under " + a.quast_dir)
    write_rows(a.out, ["sample", "sample_code", "incubation", "n_contigs", "total_length", "N50", "GC"], rows)


# --------------------------------------------------------------------------- BUSCO
BUSCO_RX = {k: re.compile(k + r":\s*([0-9.]+)%") for k in "CSDFM"}


def busco_category(c, d):
    if c >= 90 and d <= 5:
        return "HQ"
    if c >= 50 and d <= 10:
        return "MQ"
    return "LQ"


def split_prefix(prefix, samples):
    """<sample>_<bin> -> (sample, bin); the longest known sample that fits wins."""
    for s in sorted(samples, key=len, reverse=True):
        if prefix.startswith(s + "_"):
            return s, prefix[len(s) + 1:]
    s, _, b = prefix.partition("_")
    return s, b


def busco_classify(a):
    samples = {os.path.basename(p) for p in glob.glob(os.path.join(a.remag_dir, "*")) if os.path.isdir(p)}
    files = [f for f in sorted(glob.glob(os.path.join(a.busco_dir, "*", "short_summary.*.txt")))
             if os.path.getsize(f) > 0]
    print("Detected BUSCO summaries: %d" % len(files))
    if not files:
        sys.exit("ERROR: No BUSCO results found")
    for cat in ("HQ", "MQ", "LQ"):
        os.makedirs(os.path.join(a.out_dir, cat), exist_ok=True)
    rows = []
    for f in files:
        prefix = os.path.basename(os.path.dirname(f))
        sample, bin_name = split_prefix(prefix, samples)
        line = next((l for l in open(f) if "C:" in l), None)
        vals = {k: rx.search(line).group(1) if line and rx.search(line) else None for k, rx in BUSCO_RX.items()}
        if line is None or None in vals.values():
            print("WARNING: Could not parse BUSCO line for " + prefix, file=sys.stderr)
            continue
        cat = busco_category(float(vals["C"]), float(vals["D"]))
        rows.append([sample, bin_name, vals["C"], vals["S"], vals["D"], vals["F"], vals["M"], cat])
        src = os.path.join(a.remag_dir, sample, "bins", bin_name + ".fa")
        if os.path.isfile(src) and os.path.getsize(src) > 0:
            shutil.copyfile(src, os.path.join(a.out_dir, cat, "%s_%s.fa" % (sample, bin_name)))
        else:
            print("WARNING: Bin not found for " + prefix, file=sys.stderr)
    write_rows(os.path.join(a.out_dir, "busco_summary.tsv"),
               ["Sample", "Bin", "Completeness", "Single", "Duplicated", "Fragmented", "Missing", "Category"], rows)
    for cat in ("HQ", "MQ", "LQ"):
        print("%s bins: %d" % (cat, len(glob.glob(os.path.join(a.out_dir, cat, "*.fa")))))


def g6(x):
    return "%.6g" % x


def busco_per_sample(a):
    acc = {}
    with open(a.busco) as fh:
        next(fh, None)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 7:
                continue
            c = acc.setdefault(f[0], [0.0, 0.0, 0.0, 0])
            c[0] += float(f[2]); c[1] += float(f[5]); c[2] += float(f[6]); c[3] += 1
    rows = [[s, g6(v[0] / v[3]), g6(v[1] / v[3]), g6(v[2] / v[3]), v[3]] for s, v in sorted(acc.items())]
    write_rows(a.out, ["sample", "mean_completeness", "mean_fragmented", "mean_missing", "n_bins"], rows)


def num(x, cast=float):
    try:
        return cast(float(x))
    except (TypeError, ValueError):
        return cast(0)


def quast_busco_merge(a):
    busco = {}
    if os.path.isfile(a.busco):
        with open(a.busco) as fh:
            next(fh, None)
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if f and f[0]:
                    busco[f[0]] = f[1:5]
    rows = []
    with open(a.quast) as fh:
        next(fh, None)
        for line in sorted(l for l in fh if l.strip()):
            f = line.rstrip("\n").split("\t")
            b = busco.get(f[0], ["NA"] * 4)
            rows.append([f[0], f[1], f[2], num(f[3], int), num(f[4], int), num(f[5], int), "%.2f" % num(f[6]),
                         "%.6f" % num(b[0]), "%.6f" % num(b[1]), "%.6f" % num(b[2]), num(b[3], int)])
    write_rows(a.out, ["sample", "sample_code", "incubation", "n_contigs", "total_length", "N50", "GC",
                       "mean_completeness", "mean_fragmented", "mean_missing", "n_bins"], rows)


# --------------------------------------------------------------------------- taxon abundance
def taxon_abundance(a):
    if a.level not in RANKS:
        sys.exit("ERROR: LEVEL must be one of " + ", ".join(RANKS))
    col = 1 + RANKS.index(a.level)
    rows = []
    for f in sorted(glob.glob(os.path.join(a.summary_dir, "*.taxonomy_structured.tsv"))):
        sample = os.path.basename(f)[:-len(".taxonomy_structured.tsv")]
        if sample == "all_samples":
            continue
        cov_file = os.path.join(a.coverage_dir, sample + ".coverage.tsv")
        if not os.path.isfile(cov_file) or os.path.getsize(cov_file) == 0:
            print("Skipping %s (no coverage file)" % sample)
            continue
        cov = {}
        with open(cov_file) as fh:
            for line in fh:
                x = line.rstrip("\n").split("\t")
                if len(x) >= 5:
                    cov[x[0]] = x[4]          # coverage_weighted
        tot = {}
        with open(f) as fh:
            next(fh, None)
            for line in fh:
                x = line.rstrip("\n").split("\t")
                if len(x) <= col:
                    continue
                tax = x[col]
                if tax in ("", "NA") or tax in RANKS:
                    continue
                if a.level == "kingdom" and tax not in ("Bacteria", "Archaea", "Eukaryota", "Viruses"):
                    continue
                try:
                    v = float(cov.get(x[0], ""))
                except ValueError:
                    continue
                if v == 0:
                    continue
                tot[tax] = tot.get(tax, 0.0) + v
        rows += [[sample, t, g6(v)] for t, v in sorted(tot.items())]
    write_rows(a.out, ["sample", "taxon", "abundance"], rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("quast-summary")
    p.add_argument("--quast-dir", required=True); p.add_argument("--metadata", required=True)
    p.add_argument("--out", required=True)
    p = sub.add_parser("busco-classify")
    p.add_argument("--busco-dir", required=True); p.add_argument("--remag-dir", required=True)
    p.add_argument("--out-dir", required=True)
    p = sub.add_parser("busco-per-sample")
    p.add_argument("--busco", required=True); p.add_argument("--out", required=True)
    p = sub.add_parser("quast-busco-merge")
    p.add_argument("--quast", required=True); p.add_argument("--busco", required=True)
    p.add_argument("--out", required=True)
    p = sub.add_parser("taxon-abundance")
    p.add_argument("--summary-dir", required=True); p.add_argument("--coverage-dir", required=True)
    p.add_argument("--level", default="superkingdom"); p.add_argument("--out", required=True)
    a = ap.parse_args()
    {"quast-summary": quast_summary, "busco-classify": busco_classify, "busco-per-sample": busco_per_sample,
     "quast-busco-merge": quast_busco_merge, "taxon-abundance": taxon_abundance}[a.cmd](a)


if __name__ == "__main__":
    main()
