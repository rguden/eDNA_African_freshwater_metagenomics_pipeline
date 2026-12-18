#!/usr/bin/env python3
"""Summarise blastn / DIAMOND blastx hits of query contigs: one row per contig.

Standard library only. Used by the chordata_blastn and chordata_blastx pipeline steps.
Taxonomy = the NCBI-style names.dmp/nodes.dmp given on the command line (for example the CAT database taxonomy).
Taxids newer than that taxonomy are reported as 'taxid_not_in_db'. Every query contig gets a row, also when it
has no hit. The sample of each contig comes from --meta (contig and sample columns) when given, otherwise from the
contig-name prefix written by the assembly step (<sample>_k141_...). Samples in --blank-samples are flagged.

Columns per contig: best hit (highest bitscore) with its identity, e-value and lineage; the query span covered by
all hits (% of contig length); and a vote over the hits with bitscore >= 0.9 x best (as CAT's r-parameter idea):
the most common phylum / class among those hits and the fraction of them that agree.
"""
import argparse, collections, gzip, re, sys

RANKS = ["superkingdom", "kingdom", "phylum", "class", "order", "family", "genus", "species"]

def opn(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)

def read_fasta_ids(p):
    ids, lens, cur = [], {}, None
    with opn(p) as f:
        for line in f:
            if line.startswith(">"):
                cur = line[1:].split()[0]; ids.append(cur); lens[cur] = 0
            else:
                lens[cur] += len(line.strip())
    return ids, lens

def load_taxonomy(names_p, nodes_p):
    names, sci2id = {}, {}
    with opn(names_p) as f:
        for line in f:
            p = [x.strip() for x in line.split("|")]
            if p[3] == "scientific name":
                names[p[0]] = p[1]; sci2id.setdefault(p[1], p[0])
    parent, rank = {}, {}
    with opn(nodes_p) as f:
        for line in f:
            p = [x.strip() for x in line.split("|")]
            parent[p[0]] = p[1]; rank[p[0]] = p[2]
    return names, sci2id, parent, rank

def lineage(tid, names, parent, rank):
    out = {r: "NA" for r in RANKS}
    if tid not in parent:
        return out, False
    seen = 0
    while seen < 100:
        r = rank.get(tid, "")
        if r == "domain":
            r = "superkingdom"
        if r in out and out[r] == "NA":
            out[r] = names.get(tid, "NA")
        if parent.get(tid, tid) == tid:
            break
        tid = parent[tid]; seen += 1
    return out, True

def load_acc2taxid(p, wanted):
    """CAT's prot.accession2taxid file: either 'acc acc.version taxid gi' (NCBI) or 'acc.version taxid'."""
    m = {}
    with opn(p) as f:
        for line in f:
            x = line.rstrip("\n").split("\t")
            if len(x) >= 3 and x[1] in wanted:
                m[x[1]] = x[2]
            elif len(x) == 2 and x[0] in wanted:
                m[x[0]] = x[1]
    return m

def union_len(iv):
    tot, end = 0, -1
    for s, e in sorted(iv):
        if e <= end:
            continue
        tot += e - max(s, end + 1) + 1; end = e
    return tot

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["blastn", "blastx"], required=True)
    ap.add_argument("--hits", required=True); ap.add_argument("--query", required=True)
    ap.add_argument("--names", required=True); ap.add_argument("--nodes", required=True)
    ap.add_argument("--acc2taxid"); ap.add_argument("--out", required=True)
    ap.add_argument("--meta", help="optional TSV with columns contig and sample")
    ap.add_argument("--blank-samples", default="", help="comma-separated field-blank library IDs (exact match)")
    a = ap.parse_args()
    blanks = {x.strip() for x in a.blank_samples.split(",") if x.strip()}
    contig_sample = {}
    if a.meta:
        with opn(a.meta) as fh:
            head = fh.readline().rstrip("\n").split("\t")
            ci, si = head.index("contig"), head.index("sample")
            for line in fh:
                x = line.rstrip("\n").split("\t")
                if len(x) > max(ci, si):
                    contig_sample[x[ci]] = x[si]

    ids, qlen = read_fasta_ids(a.query)
    hits = collections.defaultdict(list)
    try:
        f = opn(a.hits)
    except FileNotFoundError:
        f = []
    for line in f:
        x = line.rstrip("\n").split("\t")
        if a.mode == "blastx":   # qseqid sseqid pident length qlen qstart qend slen evalue bitscore qcovhsp stitle
            h = dict(q=x[0], acc=x[1], pident=float(x[2]), alen=int(x[3]), qs=int(x[5]), qe=int(x[6]),
                     evalue=x[8], bits=float(x[9]), taxid="", title=x[11] if len(x) > 11 else "")
        else:                    # qseqid qlen sacc pident length qstart qend sstart send evalue bitscore qcovs qcovhsp staxids stitle
            h = dict(q=x[0], acc=x[2], pident=float(x[3]), alen=int(x[4]), qs=int(x[5]), qe=int(x[6]),
                     evalue=x[9], bits=float(x[10]), taxid=x[13].split(";")[0] if len(x) > 13 else "",
                     title=x[14] if len(x) > 14 else "")
        h["qs"], h["qe"] = min(h["qs"], h["qe"]), max(h["qs"], h["qe"])
        hits[h["q"]].append(h)

    names, sci2id, parent, rank = load_taxonomy(a.names, a.nodes)
    if a.mode == "blastx":
        wanted = {h["acc"] for hs in hits.values() for h in hs}
        acc2t = load_acc2taxid(a.acc2taxid, wanted) if a.acc2taxid else {}
        print(f"accessions with taxid: {sum(1 for x in wanted if x in acc2t)} / {len(wanted)}", file=sys.stderr)
        for hs in hits.values():
            for h in hs:
                h["taxid"] = acc2t.get(h["acc"], "")
    for hs in hits.values():     # fallback: '[Species name]' in the title
        for h in hs:
            if (not h["taxid"] or h["taxid"] not in parent) and h["title"]:
                m = re.search(r"\[([^\[\]]+)\]\s*$", h["title"])
                if m and m.group(1) in sci2id:
                    h["taxid"] = sci2id[m.group(1)]

    cols = ["contig", "sample", "field_blank", "contig_len", "n_hits", "query_span_pct",
            "best_acc", "best_pident", "best_aln_len", "best_evalue", "best_bitscore", "best_taxid"] + \
           [f"best_{r}" for r in RANKS] + \
           ["n_top_hits", "top_phylum", "top_phylum_frac", "top_class", "top_class_frac", "best_title"]
    n_hit = 0
    with open(a.out, "w") as out:
        out.write("\t".join(cols) + "\n")
        for c in ids:
            s = contig_sample.get(c)
            if s is None:
                m = re.match(r"^(.+?)_k\d+_", c); s = m.group(1) if m else "NA"
            row = dict(contig=c, sample=s, field_blank="yes" if s in blanks else "no",
                       contig_len=qlen[c], n_hits=len(hits.get(c, [])))
            hs = hits.get(c, [])
            if hs:
                n_hit += 1
                best = max(hs, key=lambda h: h["bits"])
                lin, ok = lineage(best["taxid"], names, parent, rank)
                top = [h for h in hs if h["bits"] >= 0.9 * best["bits"]]
                ph = collections.Counter(lineage(h["taxid"], names, parent, rank)[0]["phylum"] for h in top)
                cl = collections.Counter(lineage(h["taxid"], names, parent, rank)[0]["class"] for h in top)
                tp, tpn = ph.most_common(1)[0]; tc, tcn = cl.most_common(1)[0]
                row.update(query_span_pct=f"{100 * union_len([(h['qs'], h['qe']) for h in hs]) / qlen[c]:.1f}",
                           best_acc=best["acc"], best_pident=f"{best['pident']:.1f}", best_aln_len=best["alen"],
                           best_evalue=best["evalue"], best_bitscore=f"{best['bits']:.1f}",
                           best_taxid="NA" if not best["taxid"] else (best["taxid"] if ok else best["taxid"] + "_not_in_db"),
                           n_top_hits=len(top), top_phylum=tp, top_phylum_frac=f"{tpn / len(top):.2f}",
                           top_class=tc, top_class_frac=f"{tcn / len(top):.2f}",
                           best_title=best["title"].replace("\t", " ")[:200])
                row.update({f"best_{r}": lin[r] for r in RANKS})
            out.write("\t".join(str(row.get(k, "NA")) for k in cols) + "\n")
    print(f"{a.mode}: {len(ids)} contigs, {n_hit} with >= 1 hit -> {a.out}", file=sys.stderr)

if __name__ == "__main__":
    main()
