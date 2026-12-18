#!/usr/bin/env python3
"""Restrict formal eukaryotic taxonomic claims to class or phylum.

CAT assigns contigs by LCA against nr. Where the reference lacks African
freshwater taxa the nearest hit wins, which is what produces implausible
vertebrate genus calls. This tabulates the eukaryotic contig assignments at
phylum and class as the reportable ranks, and emits order/family/genus
separately, labelled exploratory, with the database version recorded in every
output so the provenance travels with the table.

Usage: euk_rank_restriction.py <cat_contigs_summary_dir> <metadata.tsv> <outdir>
"""
import csv, os, sys, collections, datetime

CAT_DB_VERSION = os.environ.get("CAT_DB_VERSION", "CAT nr, 20241212_CAT_nr_website")
FORMAL = ["superkingdom", "kingdom", "phylum", "class"]
EXPLORATORY = ["order", "family", "genus", "species"]

src, meta_path, outdir = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(outdir, exist_ok=True)

meta = {}
with open(meta_path) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        s = (r.get("sample") or r.get("GC_code") or "").strip()
        if s:
            meta[s] = {"incubation": r.get("incubation", ""),
                       "sample_code": r.get("sample_code", "")}

counts = collections.defaultdict(collections.Counter)   # (sample, rank) -> taxon
totals = collections.Counter()
assigned = collections.defaultdict(collections.Counter)  # sample -> rank assigned
samples = []
for fn in sorted(os.listdir(src)):
    if not fn.endswith(".taxonomy_structured.tsv"):
        continue
    s = fn.split(".")[0]
    if s not in meta:
        continue
    samples.append(s)
    with open(os.path.join(src, fn)) as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        for row in rd:
            if (row.get("superkingdom") or "").strip() != "Eukaryota":
                continue
            totals[s] += 1
            for rank in FORMAL + EXPLORATORY:
                v = (row.get(rank) or "").strip()
                if v and v != "NA":
                    counts[(s, rank)][v] += 1
                    assigned[s][rank] += 1

stamp = datetime.date.today().isoformat()
header_note = f"# database: {CAT_DB_VERSION}\t# generated: {stamp}\n"

def write_rank_table(ranks, path, label):
    with open(path, "w") as fh:
        fh.write(header_note)
        fh.write(f"# status: {label}\n")
        fh.write("sample\tsample_code\tincubation\trank\ttaxon\tn_contigs\tfrac_of_euk_contigs\n")
        for s in samples:
            tot = totals[s] or 1
            for rank in ranks:
                for taxon, n in sorted(counts[(s, rank)].items(), key=lambda x: -x[1]):
                    fh.write("%s\t%s\t%s\t%s\t%s\t%d\t%.6f\n" % (
                        s, meta[s]["sample_code"], meta[s]["incubation"],
                        rank, taxon, n, n / tot))

write_rank_table(FORMAL, os.path.join(outdir, "euk_taxonomy_formal_phylum_class.tsv"),
                 "REPORTABLE - ranks supported by the reference database")
write_rank_table(EXPLORATORY, os.path.join(outdir, "euk_taxonomy_exploratory_order_to_species.tsv"),
                 "EXPLORATORY - reference gaps make these calls unreliable; do not report as findings")

with open(os.path.join(outdir, "euk_rank_assignment_rates.tsv"), "w") as fh:
    fh.write(header_note)
    fh.write("sample\tsample_code\tincubation\teuk_contigs\t" +
             "\t".join(f"frac_{r}" for r in FORMAL + EXPLORATORY) + "\n")
    for s in samples:
        tot = totals[s] or 1
        fh.write("%s\t%s\t%s\t%d\t%s\n" % (
            s, meta[s]["sample_code"], meta[s]["incubation"], totals[s],
            "\t".join("%.4f" % (assigned[s][r] / tot) for r in FORMAL + EXPLORATORY)))

print(f"samples: {len(samples)}  eukaryotic contigs: {sum(totals.values())}")
print(f"database recorded as: {CAT_DB_VERSION}")
print("written to", outdir)
