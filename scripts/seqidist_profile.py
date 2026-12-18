#!/usr/bin/env python3
"""SeqIDist principle (Curto et al. 2025, Mol Ecol Resour 25:e14105; github.com/mcurto/eDNA_Metagenomics) for contigs.

Own implementation, standard library only. Used by the chordata_seqidist pipeline step.
  tile     cut contigs into non-overlapping read-length pieces (pseudo-reads)
  profile  filter BLAST hits, keep the best hit per query (ties -> LCA), and build the identity distribution per taxon

Kept from the paper: identity >= 90 %, query coverage >= 90 %, e-value <= 1e-10, best hit with ties -> last common
ancestor, top identity bin > 99.5 % and 1 %-wide bins below it, a taxon is supported when the mode is the top bin.
Changed:
  - hits are ranked by bitscore, then identity, then coverage (published: e-value first, which is 0.0 for long matches);
  - the last query of a file is kept (FilterBlast.py drops it when its only passing hit is on the last line);
  - whole contigs: HSPs of one subject on the same strand and close together are joined before coverage is computed;
  - hits to artificial, unclassified and uncultured/environmental records are ignored;
  - taxa with few queries are labelled, and a tie for the mode counts as NOT supported;
  - field-blank contigs (libraries given with --blank-samples) are profiled apart from the paired libraries.
BLAST columns: qseqid qlen sacc staxids pident nident length qstart qend sstart send evalue bitscore
"""
import argparse, collections, gzip, math, re, statistics, sys

RANKS = ["superkingdom", "phylum", "class", "order", "family", "genus", "species"]
SKIP_ROOTS = {"28384", "12908"}   # other sequences; unclassified sequences


def opn(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def fasta(p):
    cur, seq = None, []
    with opn(p) as f:
        for line in f:
            if line.startswith(">"):
                if cur:
                    yield cur, "".join(seq)
                cur, seq = line[1:].split()[0], []
            else:
                seq.append(line.strip())
    if cur:
        yield cur, "".join(seq)


def tile(a):
    n = 0
    with open(a.out, "w") as o:
        for c, s in fasta(a.query):
            for i in range(0, len(s), a.size):
                w = s[i:i + a.size]
                if len(w) > 50:          # the paper used reads > 50 bp
                    o.write(f">{c}|{i + 1}\n{w}\n"); n += 1
    print(f"tile: {n} pieces of <= {a.size} bp -> {a.out}")


class Tax:
    def __init__(self, names, nodes, merged):
        self.name, self.parent, self.rank, self.merged, self.cache = {}, {}, {}, {}, {}
        for line in opn(names):
            p = [x.strip() for x in line.split("|")]
            if p[3] == "scientific name":
                self.name[p[0]] = p[1]
        for line in opn(nodes):
            p = [x.strip() for x in line.split("|")]
            self.parent[p[0]] = p[1]; self.rank[p[0]] = p[2]
        for line in opn(merged):
            p = [x.strip() for x in line.split("|")]
            self.merged[p[0]] = p[1]

    def path(self, t):
        """taxids from root to t; empty when unknown"""
        t = self.merged.get(t, t)
        if t not in self.cache:
            out, x = [], t
            while x in self.parent:
                out.append(x)
                if self.parent[x] == x:
                    break
                x = self.parent[x]
            self.cache[t] = out[::-1]
        return self.cache[t]

    def skip(self, t):
        p = self.path(t)
        if not p or SKIP_ROOTS & set(p):
            return True
        return any(re.search(r"uncultured|environmental sample|metagenome", self.name.get(x, ""), re.I) for x in p)

    def lca(self, ts):
        ps = [self.path(t) for t in ts]
        out = "1"
        for lev in zip(*ps):
            if len(set(lev)) > 1:
                break
            out = lev[0]
        return out

    def ranks(self, t):
        r = dict.fromkeys(RANKS, "NA")
        for x in self.path(t):
            k = "superkingdom" if self.rank[x] == "domain" else self.rank[x]
            if k in r:
                r[k] = self.name.get(x, "NA")
        return r


def join_hsps(hs, qlen, join):
    """hs of one query x subject -> (bits, pident, coverage)"""
    hs = sorted(hs, key=lambda h: -h["bits"])
    b = hs[0]
    use, cov = [b], set(range(b["qs"], b["qe"] + 1))
    if join:
        reach = max(10000, 5 * qlen)
        for h in hs[1:]:
            if h["strand"] != b["strand"] or abs(h["ss"] - b["ss"]) > reach:
                continue
            pos = set(range(h["qs"], h["qe"] + 1))
            if len(pos & cov) > 0.1 * len(pos):
                continue
            use.append(h); cov |= pos
    return (sum(h["bits"] for h in use), 100 * sum(h["nid"] for h in use) / sum(h["alen"] for h in use), len(cov) / qlen)


def idbin(p):
    """100 = top bin (> 99.5 %); otherwise centre of a 1 %-wide bin, e.g. 99 = (98.5, 99.5]"""
    return 100 if p > 99.5 else math.ceil(p - 0.5)


def profile(a):
    tax = Tax(a.names, a.nodes, a.merged)
    blank = {x.strip() for x in a.blank_samples.split(",") if x.strip()}
    queries = {c: len(s) for c, s in fasta(a.query)}
    raw = collections.defaultdict(lambda: collections.defaultdict(list))
    nskip = 0
    for line in opn(a.hits):
        x = line.rstrip("\n").split("\t")
        assert len(x) == 13 and x[0] in queries, line[:200]
        if float(x[11]) > a.evalue:
            continue
        ts = [t for t in x[3].split(";") if t.isdigit() and not tax.skip(t)]
        if not ts:
            nskip += 1; continue
        raw[x[0]][(x[2], ";".join(sorted(ts)))].append(dict(
            nid=int(x[5]), alen=int(x[6]), qs=int(x[7]), qe=int(x[8]), ss=int(x[9]),
            strand=int(x[10]) >= int(x[9]), bits=float(x[12])))

    prof = {"best": collections.defaultdict(list), "all": collections.defaultdict(list)}
    status = collections.Counter()
    with open(a.out + "_per_query.tsv", "w") as o:
        o.write("\t".join(["query", "contig", "sample", "field_blank", "qlen", "status", "n_tied_subjects", "identity",
                           "coverage", "bitscore", "taxid", "taxon", "taxon_rank"] + RANKS) + "\n")
        for q, ql in queries.items():
            contig = q.split("|")[0]
            m = re.match(r"^(.+?)_k\d+_", contig); s = m.group(1) if m else contig.split("_")[0]
            scope = "field_blank" if s in blank else "pairs"
            base = [q, contig, s, "yes" if s in blank else "no", ql]
            subj = [(*join_hsps(h, ql, a.join), t) for (acc, t), h in raw.get(q, {}).items()]
            ok = [h for h in subj if h[1] >= a.identity and h[2] >= a.coverage]
            st = "pass" if ok else ("hit_below_filter" if subj else "no_hit")
            status[scope, st] += 1
            if not ok:
                b = max(subj, default=None)
                o.write("\t".join(map(str, base + [st, 0] + ([f"{b[1]:.2f}", f"{b[2]:.3f}", f"{b[0]:.0f}"] if b else ["NA"] * 3)
                                      + ["NA"] * (3 + len(RANKS)))) + "\n")
                continue
            top = max(h[:3] for h in ok)
            tied = [h for h in ok if h[:3] == top]
            t = tax.lca({x for h in tied for x in h[3].split(";")})
            r = tax.ranks(t)
            o.write("\t".join(map(str, base + [st, len(tied), f"{top[1]:.2f}", f"{top[2]:.3f}", f"{top[0]:.0f}", t,
                                               tax.name.get(t, "NA"), tax.rank.get(t, "NA")] + [r[k] for k in RANKS])) + "\n")
            for k in RANKS[1:]:
                prof["best"][scope, k, r[k] if r[k] != "NA" else "(not resolved)"].append((top[1], contig, s, r["class"]))
            seen = {}
            for h in ok:                  # all hits: best identity of this query per species
                for x in h[3].split(";"):
                    rr = tax.ranks(x); key = (rr["species"], rr["class"])
                    if rr["species"] != "NA":
                        seen[key] = max(seen.get(key, 0), h[1])
            for (sp, cl), p in seen.items():
                prof["all"][scope, "species", sp].append((p, contig, s, cl))

    with open(a.out + "_taxon_summary.tsv", "w") as o, open(a.out + "_histogram.tsv", "w") as hi:
        o.write("\t".join(["hits_used", "scope", "rank", "taxon", "class", "n_queries", "n_contigs", "n_libraries", "median_identity",
                           "mode_bin", "pct_in_top_bin", "verdict", "few_queries"]) + "\n")
        hi.write("\t".join(["hits_used", "scope", "rank", "taxon", "identity_bin", "n_queries"]) + "\n")
        for used, d in prof.items():
            for (scope, k, taxon), v in sorted(d.items(), key=lambda kv: (kv[0][0], RANKS.index(kv[0][1]), -len(kv[1]), kv[0][2])):
                c = collections.Counter(idbin(x[0]) for x in v)
                mx = max(c.values())
                mode = min(b for b in c if c[b] == mx)      # tie -> lower bin (conservative)
                verdict = "NA" if taxon == "(not resolved)" else ("supported" if mode == 100 else "mode_below_99.5")
                cl = sorted({x[3] for x in v})
                o.write("\t".join(map(str, [used, scope, k, taxon, cl[0] if len(cl) == 1 else "mixed", len(v), len({x[1] for x in v}),
                                            len({x[2] for x in v}), f"{statistics.median(x[0] for x in v):.2f}",
                                            ">99.5" if mode == 100 else mode, f"{100 * c[100] / len(v):.1f}", verdict,
                                            "yes" if len(v) < a.min_n else "no"])) + "\n")
                for b in sorted(c):
                    hi.write("\t".join(map(str, [used, scope, k, taxon, ">99.5" if b == 100 else b, c[b]])) + "\n")
    print(f"profile: {len(queries)} queries; ignored artificial/unclassified/uncultured hits: {nskip}")
    for k in sorted(status):
        print("  ", *k, status[k])


ap = argparse.ArgumentParser()
sub = ap.add_subparsers(dest="cmd", required=True)
p = sub.add_parser("tile")
p.add_argument("--query", required=True); p.add_argument("--out", required=True); p.add_argument("--size", type=int, default=150)
p = sub.add_parser("profile")
for x in ("query", "hits", "names", "nodes", "merged", "out"):
    p.add_argument("--" + x, required=True)
p.add_argument("--identity", type=float, default=90); p.add_argument("--coverage", type=float, default=0.9)
p.add_argument("--evalue", type=float, default=1e-10); p.add_argument("--min-n", type=int, default=10)
p.add_argument("--join", action="store_true", help="join HSPs per subject (whole contigs)")
p.add_argument("--blank-samples", default="", help="comma-separated field-blank library IDs (exact match)")
a = ap.parse_args()
{"tile": tile, "profile": profile}[a.cmd](a)
