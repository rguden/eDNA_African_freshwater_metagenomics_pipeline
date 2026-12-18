#!/usr/bin/env python3
"""Sample, pair and arm lookups from the pipeline metadata table. Standard library only.

The metadata is a tab-separated table with a header. The library ID is the column
`sample` (or `GC_code` in older tables); `incubation` is `long`/`short` (or
`standard`/`reduced`); `sample_code` ends in `-L` (standard arm) or `-S` (reduced arm).
The pair (site) name is `sample_code` without that suffix, for example C-02-L -> C-02.

Library IDs are always matched exactly, never by prefix (S24 is not S241).

  pipeline_meta.py --metadata M samples                  one library ID per line, sorted (C locale)
  pipeline_meta.py --metadata M pairs [--exclude P,...]  pair, standard library, reduced library
  pipeline_meta.py --metadata M libs                     sample, incubation, sample_code (with header)
  pipeline_meta.py --metadata M lookup LIB               pair, arm, sample_code of one library
  pipeline_meta.py --metadata M pick-sample N            the N-th library of that sorted list (1-based, array jobs)
  pipeline_meta.py --metadata M pick-pair N [--exclude]  the N-th pair line (1-based, for array jobs)
"""
import argparse
import csv
import sys

ARM = {"long": "standard", "standard": "standard", "short": "reduced", "reduced": "reduced"}


def read_metadata(path):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows:
        sys.exit("ERROR: metadata table is empty: " + path)
    id_col = "sample" if "sample" in rows[0] else ("GC_code" if "GC_code" in rows[0] else None)
    if id_col is None:
        sys.exit("ERROR: metadata needs a 'sample' (or 'GC_code') column: " + path)
    out, seen = [], set()
    for r in rows:
        lib = (r.get(id_col) or "").strip()
        if not lib:
            continue
        if lib in seen:
            sys.exit("ERROR: duplicate library ID in metadata: " + lib)
        seen.add(lib)
        code = (r.get("sample_code") or "").strip()
        inc = (r.get("incubation") or "").strip().lower()
        arm = ARM.get(inc)
        if arm is None and code.endswith("-L"):
            arm = "standard"
        elif arm is None and code.endswith("-S"):
            arm = "reduced"
        pair = code[:-2] if code.endswith(("-L", "-S")) else (code or "NA")
        out.append(dict(sample=lib, incubation=inc or "NA", sample_code=code or "NA",
                        pair=pair, arm=arm or "NA"))
    return out


def pairs(rows, exclude=()):
    by = {}
    for r in rows:
        if r["pair"] == "NA" or r["arm"] == "NA" or r["pair"] in exclude:
            continue
        slot = by.setdefault(r["pair"], {})
        if r["arm"] in slot:
            sys.exit("ERROR: pair %s has two %s libraries (%s, %s)" % (r["pair"], r["arm"], slot[r["arm"]], r["sample"]))
        slot[r["arm"]] = r["sample"]
    out = []
    for p in sorted(by):
        if "standard" in by[p] and "reduced" in by[p]:
            out.append((p, by[p]["standard"], by[p]["reduced"]))
        else:
            print("WARNING: pair %s is incomplete and is left out" % p, file=sys.stderr)
    return out


def pick(items, n):
    try:
        i = int(n)
    except ValueError:
        sys.exit("ERROR: index must be an integer, got " + str(n))
    if i < 1 or i > len(items):
        sys.exit("ERROR: index %d outside 1..%d" % (i, len(items)))
    return items[i - 1]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--metadata", required=True)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("samples")
    sub.add_parser("libs")
    for name in ("pairs", "pick-pair"):
        p = sub.add_parser(name)
        if name == "pick-pair":
            p.add_argument("index")
        p.add_argument("--exclude", default="", help="comma-separated pair names to leave out (e.g. a field blank)")
    p = sub.add_parser("lookup")
    p.add_argument("library")
    p = sub.add_parser("pick-sample")
    p.add_argument("index")
    a = ap.parse_args()

    rows = read_metadata(a.metadata)
    if a.cmd == "samples":
        for s in sorted(r["sample"] for r in rows):
            print(s)
    elif a.cmd == "libs":
        print("sample\tincubation\tsample_code")
        for r in rows:
            print("%s\t%s\t%s" % (r["sample"], r["incubation"], r["sample_code"]))
    elif a.cmd in ("pairs", "pick-pair"):
        excl = {x.strip() for x in a.exclude.split(",") if x.strip()}
        ps = pairs(rows, excl)
        if a.cmd == "pairs":
            for p in ps:
                print("\t".join(p))
        else:
            print("\t".join(pick(ps, a.index)))
    elif a.cmd == "lookup":
        hit = [r for r in rows if r["sample"] == a.library]
        if not hit:
            sys.exit("ERROR: library not in metadata: " + a.library)
        print("%s\t%s\t%s" % (hit[0]["pair"], hit[0]["arm"], hit[0]["sample_code"]))
    elif a.cmd == "pick-sample":
        print(pick(sorted(r["sample"] for r in rows), a.index))


if __name__ == "__main__":
    main()
