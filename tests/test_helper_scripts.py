"""Tests for the Python helpers in scripts/ and the steps that call them.

Run with: python -m unittest discover -s tests -v
Only the standard library is needed; the pipeline tests also need Bash.
"""

import csv
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "eDNA_African_freshwater_metagenomics_pipeline.sh"
HELPERS = ROOT / "scripts"
BASH = shutil.which("bash")

METADATA = (
    "sample\tincubation\tsample_code\tsite\n"
    "S24\tlong\tC-02-L\tcave\n"
    "S241\tshort\tC-02-S\tcave\n"
    "S2\tlong\tC-03-L\tcave\n"
    "S21\tshort\tC-03-S\tcave\n"
    "S5\tlong\tC-08-L\tblank\n"
    "S247\tshort\tC-08-S\tblank\n"
    "S99\tlong\tC-40-L\tunpaired\n"
)


def helper(*arguments):
    return subprocess.run([sys.executable, str(HELPERS / arguments[0]), *arguments[1:]],
                          capture_output=True, text=True, check=False)


def read_tsv(path):
    with open(path, encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


class Fixture(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.output = self.root / "output"
        self.metadata = self.write("metadata.tsv", METADATA)

    def write(self, relative, text):
        path = self.root / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8", newline="\n")
        return path


class PipelineMetaTests(Fixture):
    def test_pairs_match_ids_exactly_and_skip_incomplete(self):
        result = helper("pipeline_meta.py", "--metadata", str(self.metadata), "pairs")
        self.assertEqual(result.returncode, 0, result.stderr)
        pairs = [line.split("\t") for line in result.stdout.splitlines()]
        self.assertEqual(pairs, [["C-02", "S24", "S241"], ["C-03", "S2", "S21"], ["C-08", "S5", "S247"]])
        self.assertIn("C-40", result.stderr)

    def test_blank_pair_can_be_excluded(self):
        result = helper("pipeline_meta.py", "--metadata", str(self.metadata), "pairs", "--exclude", "C-08")
        self.assertNotIn("C-08", result.stdout)

    def test_array_index_uses_sorted_libraries(self):
        result = helper("pipeline_meta.py", "--metadata", str(self.metadata), "pick-sample", "2")
        self.assertEqual(result.stdout.strip(), "S21")
        bad = helper("pipeline_meta.py", "--metadata", str(self.metadata), "pick-sample", "99")
        self.assertNotEqual(bad.returncode, 0)

    def test_lookup_reports_arm(self):
        result = helper("pipeline_meta.py", "--metadata", str(self.metadata), "lookup", "S241")
        self.assertEqual(result.stdout.strip().split("\t"), ["C-02", "reduced", "C-02-S"])


class AssemblyTableTests(Fixture):
    QUAST = ("Assembly                    final\n"
             "# contigs (>= 0 bp)         {n}\n"
             "Total length (>= 0 bp)      {length}\n"
             "N50                         {n50}\n"
             "GC (%)                      {gc}\n")

    def test_quast_summary_and_busco_merge(self):
        self.write("output/quast/S24/report.txt", self.QUAST.format(n=10, length=50000, n50=4000, gc=41.5))
        self.write("output/quast/S241/report.txt", self.QUAST.format(n=12, length=40000, n50=3000, gc=40.25))
        summary = self.output / "quast/quast_summary.tsv"
        result = helper("assembly_tables.py", "quast-summary", "--quast-dir", str(self.output / "quast"),
                        "--metadata", str(self.metadata), "--out", str(summary))
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = {r["sample"]: r for r in read_tsv(summary)}
        self.assertEqual(rows["S241"]["sample_code"], "C-02-S")
        self.assertEqual(rows["S24"]["N50"], "4000")

        busco = self.write("output/busco_classified/busco_summary_per_sample.tsv",
                           "sample\tmean_completeness\tmean_fragmented\tmean_missing\tn_bins\nS24\t55.5\t2\t42.5\t2\n")
        merged = self.output / "quast/quast_busco_merged.tsv"
        result = helper("assembly_tables.py", "quast-busco-merge", "--quast", str(summary),
                        "--busco", str(busco), "--out", str(merged))
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = {r["sample"]: r for r in read_tsv(merged)}
        self.assertEqual(rows["S24"]["mean_completeness"], "55.500000")
        self.assertEqual(rows["S241"]["n_bins"], "0")
        self.assertEqual(rows["S241"]["GC"], "40.25")

    def test_busco_classify_splits_sample_ids_with_underscores(self):
        line = "\tC:{c}%[S:{s}%,D:{d}%],F:1.0%,M:{m}%,n:255\n"
        self.write("output/busco/lake_a_bin.1/short_summary.specific.eukaryota_odb10.txt", line.format(c=95, s=93, d=2, m=4))
        self.write("output/busco/lake_a_bin.2/short_summary.specific.eukaryota_odb10.txt", line.format(c=60, s=50, d=10, m=39))
        self.write("output/busco/lake_a_bin.3/short_summary.specific.eukaryota_odb10.txt", line.format(c=95, s=80, d=15, m=4))
        self.write("output/remag/lake_a/bins/bin.1.fa", ">c1\nACGT\n")
        result = helper("assembly_tables.py", "busco-classify", "--busco-dir", str(self.output / "busco"),
                        "--remag-dir", str(self.output / "remag"), "--out-dir", str(self.output / "busco_classified"))
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = {r["Bin"]: r for r in read_tsv(self.output / "busco_classified/busco_summary.tsv")}
        self.assertEqual({r["Sample"] for r in rows.values()}, {"lake_a"})
        self.assertEqual([rows[b]["Category"] for b in ("bin.1", "bin.2", "bin.3")], ["HQ", "MQ", "LQ"])
        self.assertTrue((self.output / "busco_classified/HQ/lake_a_bin.1.fa").is_file())

    def test_taxon_abundance_weights_by_coverage(self):
        header = "contig\tsuperkingdom\tkingdom\tphylum\tclass\torder\tfamily\tgenus\tspecies\n"
        self.write("output/cat_contigs_summary/S24.taxonomy_structured.tsv",
                   header + "c1\tEukaryota\tNA\tChordata\tNA\tNA\tNA\tNA\tNA\n"
                            "c2\tEukaryota\tNA\tChordata\tNA\tNA\tNA\tNA\tNA\n"
                            "c3\tBacteria\tNA\tphylum\tNA\tNA\tNA\tNA\tNA\n"
                            "c4\tEukaryota\tNA\tNA\tNA\tNA\tNA\tNA\tNA\n")
        self.write("output/coverage_coverm/S24.coverage.tsv",
                   "contig\ta\tb\tc\tcoverage_weighted\nc1\t0\t0\t0\t2.5\nc2\t0\t0\t0\t1.5\nc3\t0\t0\t0\t9\n")
        out = self.output / "cat_contigs_summary/taxon_abundance_phylum.tsv"
        result = helper("assembly_tables.py", "taxon-abundance", "--summary-dir", str(self.output / "cat_contigs_summary"),
                        "--coverage-dir", str(self.output / "coverage_coverm"), "--level", "phylum", "--out", str(out))
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(read_tsv(out), [{"sample": "S24", "taxon": "Chordata", "abundance": "4"}])


class CatRanksTests(Fixture):
    def test_starred_and_unknown_taxids_stay_unresolved(self):
        self.write("tax/names.dmp", "2759\t|\tEukaryota\t|\t\t|\tscientific name\t|\n"
                                    "7711\t|\tChordata\t|\t\t|\tscientific name\t|\n")
        self.write("tax/nodes.dmp", "2759\t|\t1\t|\tsuperkingdom\t|\n7711\t|\t2759\t|\tphylum\t|\n")
        source = self.write("in.txt", "# contig\tclassification\treason\tlineage\tscores\n"
                                      "c1\ttaxid assigned\tx\t1;2759;7711\t1\n"
                                      "c2\ttaxid assigned\tx\t1;2759*\t1\n"
                                      "c3\tno taxid assigned\tx\n")
        out = self.root / "out.tsv"
        result = helper("cat_ranks.py", "table", "--input", str(source), "--taxonomy-dir", str(self.root / "tax"),
                        "--id-column", "contig", "--out", str(out))
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = {r["contig"]: r for r in read_tsv(out)}
        self.assertEqual(rows["c1"]["phylum"], "Chordata")
        self.assertEqual(rows["c2"]["superkingdom"], "NA")
        self.assertEqual(rows["c3"]["superkingdom"], "NA")


class FollowUpTableTests(Fixture):
    def test_merge_masks_keeps_union_of_soft_masks(self):
        dust = self.write("dust.fa", ">a\nACgtACGT\n")
        rm = self.write("rm.fa", ">a\nACGTacGT\n")
        out = self.root / "masked.fa"
        result = helper("followup_tables.py", "merge-masks", "--dust", str(dust), "--repeatmasker", str(rm), "--out", str(out))
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(out.read_text().split("\n")[1], "ACgtacGT")

    def test_select_query_takes_all_chordata_and_capped_controls(self):
        self.write("identity.tsv", "sample\tgroup\tcontig\tn_orfs\tmedian_pident\tmax_pident\tfrac_ge70\tfrac_ge90\n"
                                   "S24\tChordata\tS24_k141_1\t3\t80\t90\t1\t0\n"
                                   "S241\tChordata\tS241_k141_1\t3\t70\t90\t1\t0\n"
                                   "S24\tFungi\tS24_k141_2\t3\t99\t99\t1\t1\n"
                                   "S24\tFungi\tS24_k141_3\t3\t50\t60\t0\t0\n")
        self.write("tiara_clean/S24/euk_clean.fa", ">S24_k141_1\nACGT\n>S24_k141_2\nGGGG\n>S24_k141_3\nTTTT\n")
        self.write("tiara_clean/S241/euk_clean.fa", ">S241_k141_1\nCCCC\n")
        fasta, meta = self.root / "q.fa", self.root / "q.meta.tsv"
        result = helper("followup_tables.py", "select-query", "--identity", str(self.root / "identity.tsv"),
                        "--groups", "Chordata,Fungi:1", "--contig-dir", str(self.root / "tiara_clean"),
                        "--out-fasta", str(fasta), "--out-meta", str(meta))
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = {r["contig"]: r for r in read_tsv(meta)}
        self.assertEqual(set(rows), {"S24_k141_1", "S241_k141_1", "S24_k141_2"})
        self.assertEqual(rows["S241_k141_1"]["sample"], "S241")

    def test_fastp_pairs(self):
        report = self.write("fastp.json", '{"summary": {"after_filtering": {"total_reads": 1000}}}')
        result = helper("followup_tables.py", "fastp-pairs", "--json", str(report))
        self.assertEqual(result.stdout.strip(), "500")


class RepositoryConsistencyTests(unittest.TestCase):
    def test_every_resource_step_exists_in_the_pipeline(self):
        text = SCRIPT.read_text(encoding="utf-8")
        labels = set()
        for line in text.splitlines():
            match = re.match(r"^([A-Za-z0-9_|]+)\)\s*$", line)
            if match:
                labels.update(match.group(1).split("|"))
        with open(ROOT / "config/resources.tsv", encoding="utf-8", newline="") as handle:
            steps = [row["step"] for row in csv.DictReader(handle, delimiter="\t")]
        self.assertTrue(steps)
        self.assertEqual([s for s in steps if s not in labels], [])

    def test_colinearity_scorer_is_unchanged(self):
        import hashlib
        digest = hashlib.sha256((HELPERS / "v4b_colinearity_r2.py").read_bytes()).hexdigest()
        self.assertEqual(digest, "01dddef1613b2ec2dc90fc9b57df197a81c16900f260a0b8d43d785617336fd7")

    def test_helpers_compile(self):
        for path in sorted(HELPERS.glob("*.py")):
            compile(path.read_text(encoding="utf-8"), str(path), "exec")


@unittest.skipUnless(BASH, "Bash is required to exercise the pipeline dispatcher")
class PipelineStepTests(Fixture):
    def run_pipeline(self, *arguments):
        environment = os.environ.copy()
        environment.update(OUTPUT_DIR=str(self.output), READS_DIR=str(self.root / "reads"),
                           METADATA=str(self.metadata), CAT_TAX=str(self.root / "tax"), THREADS="1",
                           PYTHON=sys.executable)
        return subprocess.run([BASH, str(SCRIPT), *arguments], cwd=self.root, env=environment,
                              capture_output=True, text=True, timeout=30, check=False)

    def test_quast_and_busco_steps_chain(self):
        report = AssemblyTableTests.QUAST.format(n=3, length=9000, n50=3000, gc=40.0)
        self.write("output/quast/S24/report.txt", report)
        self.write("output/busco/S24_bin.1/short_summary.specific.eukaryota_odb10.txt",
                   "\tC:91.0%[S:90.0%,D:1.0%],F:1.0%,M:8.0%,n:255\n")
        self.write("output/remag/S24/bins/bin.1.fa", ">c1\nACGT\n")
        result = self.run_pipeline("-s", "quast_summary,busco_classify,busco_summary_sample,quast_busco_merged")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        rows = read_tsv(self.output / "quast/quast_busco_merged.tsv")
        self.assertEqual(rows[0]["sample"], "S24")
        self.assertEqual(rows[0]["incubation"], "long")
        self.assertEqual(rows[0]["n_bins"], "1")
        self.assertFalse((self.root / "tmp.quast").exists())

    def test_pair_step_requires_pair_or_index(self):
        result = self.run_pipeline("-s", "depth_match")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("needs PAIR", result.stdout + result.stderr)


if __name__ == "__main__":
    unittest.main()
