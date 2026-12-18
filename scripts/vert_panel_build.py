#!/usr/bin/env python3
"""Vertebrate panel v3 (2026-12-17): the v2 panel plus GenBank assemblies. Standard library only.

v2 took RefSeq only and found a genome for 29 of 76 species (18 of 36 families). Here every species
that has any assembly is included, GenBank ones too, so that a miss means something for the Congo
Basin families as well. Why not NCBI nt instead: see the README.

The 29 assemblies v2 chose are KEPT, by accession, and their cached files are reused. Only species
that v2 had no genome for get a new assembly. A change in the gate counts is then caused by the
added species, not by swapping the reference of a species that was already there. Where a better
assembly now exists for a v2 species, the audit says so, and nothing is changed.

  vert_panel_build.py <panel_species.tsv> <dest_dir> [--dry-run]

--dry-run resolves the assemblies and writes the audit without downloading anything.

Environment (both optional):
  VERT_PANEL_PREVIOUS    folder of the previous (v2) panel; its refseq_availability.tsv fixes which assembly
                         is kept for each species it already had
  VERT_PANEL_CACHE_DIRS  colon-separated folders searched for <accession>.fna.gz before downloading
"""
import gzip
import os
import sys
import time
import urllib.request

SUMMARIES = [("RefSeq", "refseq", "vertebrate_other"), ("RefSeq", "refseq", "vertebrate_mammalian"),
             ("GenBank", "genbank", "vertebrate_other"), ("GenBank", "genbank", "vertebrate_mammalian")]
URL = "https://ftp.ncbi.nlm.nih.gov/genomes/%s/%s/assembly_summary.txt"
V2DIR = os.environ.get("VERT_PANEL_PREVIOUS", "")
CACHES = [c for c in os.environ.get("VERT_PANEL_CACHE_DIRS", V2DIR).split(":") if c]
LVL = {"Complete Genome": 0, "Chromosome": 1, "Scaffold": 2, "Contig": 3}
CAT = {"reference genome": 0, "representative genome": 1, "na": 2}
SRC = {"RefSeq": 0, "GenBank": 1}


def get(url, tries=4):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=900) as fh:
                return fh.read()
        except Exception as exc:                                  # noqa: BLE001
            if i == tries - 1:
                raise
            print("  retry %d/%d (%s)" % (i + 1, tries - 1, exc), flush=True)
            time.sleep(20 * (i + 1))
    return None


def load_summaries():
    """accession -> record, for every latest, full-representation vertebrate assembly."""
    out = {}
    for source, repo, grp in SUMMARIES:
        print("fetching", URL % (repo, grp), flush=True)
        text = get(URL % (repo, grp)).decode("utf-8", "replace").splitlines()
        head = None
        for line in text:
            if line.startswith("#"):
                if line.startswith("#assembly_accession") or "\tftp_path" in line:
                    head = line.lstrip("#").rstrip("\n").split("\t")
                continue
            if head is None:
                sys.exit("ERROR: no header in " + (URL % (repo, grp)))
            f = line.rstrip("\n").split("\t")
            r = dict(zip(head, f))
            if r.get("version_status") != "latest" or r.get("genome_rep") != "Full":
                continue
            if r.get("asm_not_live_date", "na") not in ("na", ""):
                continue
            if not r.get("ftp_path", "").startswith(("http", "ftp")):
                continue
            r["source"] = source
            out[r["assembly_accession"]] = r
        print("  kept %d assemblies so far" % len(out), flush=True)
    return out


def num(r, key):
    try:
        return int(r.get(key, "") or 0)
    except ValueError:
        return 0


def contiguity(r):
    """Mean contig length in kb: a stand-in for N50, which the summary file does not carry."""
    size, n = num(r, "genome_size"), num(r, "contig_count")
    return size / n / 1000.0 if size and n else 0.0


def main(species_tsv, dest, dry):
    want = []
    for line in open(species_tsv):
        line = line.rstrip("\n")
        if line:
            fam, sp = line.split("\t")
            want.append((fam, sp))
    if len(want) != len(set(s for _, s in want)):
        sys.exit("ERROR: duplicate species in " + species_tsv)
    print("species requested: %d in %d families" % (len(want), len(set(f for f, _ in want))))

    # what v2 chose, so it can be kept exactly
    v2 = {}
    v2audit = os.path.join(V2DIR, "refseq_availability.tsv") if V2DIR else ""
    if v2audit and os.path.exists(v2audit):
        with open(v2audit) as fh:
            next(fh)
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) >= 4 and f[2] == "yes":
                    v2[f[1]] = f[3]
    print("assemblies kept from v2: %d" % len(v2))

    all_asm = load_summaries()
    by_species = {}
    for r in all_asm.values():
        bits = r.get("organism_name", "").split()
        if len(bits) >= 2:
            by_species.setdefault(" ".join(bits[:2]).lower(), []).append(r)

    os.makedirs(dest, exist_ok=True)
    chosen, rows = [], []
    for fam, sp in want:
        cands = by_species.get(sp.lower(), [])
        keep = v2.get(sp)
        rec = None
        if keep:
            rec = all_asm.get(keep)
            if rec is None:                      # withdrawn since v2: fall back to the cached file
                rec = {"assembly_accession": keep, "source": "RefSeq", "assembly_level": "NA",
                       "organism_name": sp, "ftp_path": ""}
        elif cands:
            rec = sorted(cands, key=lambda r: (LVL.get(r.get("assembly_level"), 4), -contiguity(r),
                                               CAT.get(r.get("refseq_category"), 3),
                                               SRC[r["source"]], r["assembly_accession"]))[0]
        better = "NA"
        if keep and cands:
            best = sorted(cands, key=lambda r: (LVL.get(r.get("assembly_level"), 4), -contiguity(r)))[0]
            cur = LVL.get((rec or {}).get("assembly_level"), 4), -contiguity(rec or {})
            if (LVL.get(best.get("assembly_level"), 4), -contiguity(best)) < cur:
                better = "%s (%s)" % (best["assembly_accession"], best.get("assembly_level"))
        if rec is not None:
            chosen.append((fam, sp, rec))
        rows.append([fam, sp, "yes" if keep else "no",
                     (rec or {}).get("source", "none"), (rec or {}).get("assembly_accession", "NA"),
                     (rec or {}).get("assembly_level", "NA"), (rec or {}).get("organism_name", "NA"),
                     num(rec or {}, "genome_size") or "NA", num(rec or {}, "contig_count") or "NA",
                     num(rec or {}, "scaffold_count") or "NA",
                     "%.1f" % contiguity(rec) if rec and contiguity(rec) else "NA", better])

    fams_with = set(f for f, _, _ in chosen)
    print("\nspecies with a genome: %d of %d (v2: %d);  families: %d of %d (v2: 18)"
          % (len(chosen), len(want), len(v2), len(fams_with), len(set(f for f, _ in want))))
    print("added by v3: %d species" % (len(chosen) - len(v2)))
    for fam in sorted(set(f for f, _ in want)):
        got = [sp for f, sp, _ in chosen if f == fam]
        tot = [sp for f, sp in want if f == fam]
        print("  %-20s %2d/%-2d%s" % (fam, len(got), len(tot), "   <-- NO GENOME IN FAMILY" if not got else ""))

    written = {}
    if not dry:
        out_fa = os.path.join(dest, "vert_nuc3.fasta")
        tmp_fa = out_fa + ".part"
        print("\nwriting", out_fa, flush=True)
        with open(tmp_fa, "w") as out:
            for fam, sp, rec in chosen:
                acc = rec["assembly_accession"]
                path = None
                for c in CACHES + [dest]:
                    p = os.path.join(c, acc + ".fna.gz")
                    if os.path.exists(p) and os.path.getsize(p) > 0:
                        path = p
                        break
                if path is None:
                    if not rec.get("ftp_path"):
                        sys.exit("ERROR: no cached file and no path for " + acc)
                    base = rec["ftp_path"].rstrip("/").split("/")[-1]
                    url = rec["ftp_path"].replace("ftp://", "https://") + "/" + base + "_genomic.fna.gz"
                    path = os.path.join(dest, acc + ".fna.gz")
                    print("  downloading %-34s %s" % (sp, acc), flush=True)
                    data = get(url)
                    with open(path + ".part", "wb") as fh:
                        fh.write(data)
                    os.rename(path + ".part", path)
                n = b = 0
                label = sp.replace(" ", "_")
                with gzip.open(path, "rt") as fh:
                    for line in fh:
                        if line.startswith(">"):
                            n += 1
                            out.write(">%s|species:%s\n" % (line[1:].split()[0], label))
                        else:
                            out.write(line)
                            b += len(line.strip())
                written[sp] = (n, b)
                print("  %-34s %-18s %7d seqs %8.1f Mb" % (sp, acc, n, b / 1e6), flush=True)
        os.rename(tmp_fa, out_fa)
        print("panel written: %d genomes, %.1f GB" % (len(chosen), os.path.getsize(out_fa) / 1e9))

    audit = os.path.join(dest, "panel_v3_audit.tsv")
    with open(audit, "w") as fh:
        fh.write("family\tspecies\tin_v2\tsource\taccession\tassembly_level\torganism_name\t"
                 "genome_size\tcontig_count\tscaffold_count\tmean_contig_kb\tbetter_available\t"
                 "seqs_written\tbases_written\n")
        for r in rows:
            n, b = written.get(r[1], ("NA", "NA"))
            fh.write("\t".join(map(str, r + [n, b])) + "\n")
    print("audit ->", audit)


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(args) != 2:
        sys.exit(__doc__)
    main(args[0], args[1], "--dry-run" in sys.argv)
