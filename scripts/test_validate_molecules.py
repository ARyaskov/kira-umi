"""Public CLI regressions for the scientific validation comparators."""

import gzip
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


SCRIPT = Path(__file__).with_name("validate_molecules.py")


class CliCase(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)

    def write(self, path, data, compressed=False):
        destination = self.root / path
        destination.parent.mkdir(parents=True, exist_ok=True)
        if compressed:
            destination = destination.with_name(destination.name + ".gz")
            with gzip.open(destination, "wt", encoding="ascii") as output:
                output.write(data)
        else:
            destination.write_text(data, encoding="ascii")
        return destination

    def run_cli(self, *args, status=0):
        result = subprocess.run(
            [sys.executable, str(SCRIPT), *map(str, args)],
            text=True,
            capture_output=True,
            check=False,
        )
        self.assertEqual(result.returncode, status, (result.stdout, result.stderr))
        if status == 2:
            self.assertEqual(result.stdout, "")
            return result.stderr
        return json.loads(result.stdout)

    def mex(self, directory, cells, genes, counts, *, compressed=False, genes_name="features.tsv"):
        self.write(f"{directory}/barcodes.tsv", "".join(f"{c}\n" for c in cells), compressed)
        self.write(f"{directory}/{genes_name}", "".join(
            f"{g}\t{g.upper()}\n" for g in genes
        ), compressed)
        self.write(
            f"{directory}/matrix.mtx",
            "%%MatrixMarket matrix coordinate integer general\n% test fixture\n"
            f"{len(genes)} {len(cells)} {len(counts)}\n"
            + "".join(f"{feature} {cell} {count}\n" for feature, cell, count in counts),
            compressed,
        )
        return self.root / directory

class ValidationTest(CliCase):
    def test_mex_joins_axes_and_rejects_label_swaps_with_equal_totals(self):
        exact = (1 << 54) + 1
        ref = self.mex("oracle", ["c1", "c2"], ["g1", "g2", "zero"], [(1, 1, exact), (2, 2, 7)])
        cand = self.mex(
            "candidate", ["pool:c2", "pool:c1"], ["zero", "g2", "g1"],
            [(2, 1, 2), (3, 2, exact), (2, 1, 5), (1, 1, 0)], compressed=True,
        )
        rename = self.write("rename.tsv", "pool:c1\tc1\npool:c2\tc2\n")
        args = ("mex", "--reference-mex", ref, "--candidate-mex", cand, "--cell-map", rename)
        same = self.run_cli(*args)["matrix"]
        self.assertTrue(same["match"])
        self.assertEqual(same["reference_molecules"], exact + 7)
        self.assertEqual(same["delta_histogram"], {"0": 2})
        self.assertEqual(same["zero_in_both_pairs"], 4)
        self.write("candidate/features.tsv", "zero\tZERO\ng1\tG1\ng2\tG2\n", compressed=True)
        unequal = self.run_cli(*args, status=1)["matrix"]
        self.assertEqual(unequal["reference_molecules"], unequal["candidate_molecules"])
        self.assertEqual(unequal["different_pairs"], 4)
        self.assertIn({
            "cell": "c1", "feature_id": "g1", "reference": exact, "candidate": 0, "delta": -exact,
        }, unequal["mismatch_examples"])
        self.assertFalse(self.run_cli(*args, "--report-only")["matrix"]["match"])

    def test_mex_rejects_invalid_counts_and_compares_zero_axes(self):
        ref = self.mex("oracle", ["c"], ["g", "zero"], [(1, 1, 2)], genes_name="genes.tsv")
        cand = self.mex("candidate", ["c"], ["g"], [(1, 1, 2)])
        args = ("mex", "--reference-mex", ref, "--candidate-mex", cand)
        report = self.run_cli(*args, status=1)["matrix"]
        self.assertEqual(report["different_pairs"], 0)
        self.assertEqual(report["features"]["reference_only_examples"], ["zero"])
        self.write("candidate/matrix.mtx", "%%MatrixMarket matrix coordinate integer general\n1 1 2\n1 1 1\n")
        self.assertIn("declared 2 entries, found 1", self.run_cli(*args, status=2))
        self.write("candidate/matrix.mtx", "%%MatrixMarket matrix coordinate integer general\n1 1 1\n1 1 -1\n")
        self.assertIn("negative count", self.run_cli(*args, status=2))

    @staticmethod
    def sam_row(name, flag, raw, corrected, group="lane1"):
        fields = [name, str(flag), "chr1", "1", "60", "1M", "*", "0", "0", "A", "I"]
        fields += [f"RG:Z:{group}", f"UR:Z:{raw}", f"UB:Z:{corrected}"]
        return "\t".join(fields) + "\n"

    def test_starsolo_matches_per_primary_segment_and_rejects_missing_read(self):
        ref_mex = self.mex("oracle", ["c"], ["g"], [(1, 1, 2)])
        cand_mex = self.mex("candidate", ["c"], ["g"], [(1, 1, 2)])
        rows = [
            self.sam_row("pair", 65, "ACGA", "ACGT"),
            self.sam_row("pair", 129, "TGCA", "-"),
            self.sam_row("pair", 65, "CAAA", "CAAA", group="lane2"),
        ]
        ref = self.write("reference.sam", "@SQ\tSN:chr1\tLN:100\n" + "".join(rows))
        cand = self.write(
            "candidate.sam", "".join(reversed(rows)) + self.sam_row("pair", 321, "ACGA", "GGGG")
        )
        args = (
            "starsolo", "--reference-mex", ref_mex, "--candidate-mex", cand_mex,
            "--reference-sam", ref, "--candidate-sam", cand,
        )
        match = self.run_cli(*args)["read_umis"]
        self.assertEqual(match["outcomes"], {"corrected_match": 2, "both_unassigned": 1})
        cand = self.write(
            "candidate.sam",
            self.sam_row("pair", 65, "ACGA", "ACGA") + rows[1],
        )
        unequal = self.run_cli(*args, status=1)["read_umis"]
        self.assertEqual(unequal["outcomes"], {
            "corrected_umi_mismatch": 1, "reference_only": 1, "both_unassigned": 1,
        })
        self.assertEqual(unequal["mismatch_examples"][0]["segment"], 1)
        self.assertEqual(unequal["mismatch_examples"][1]["read_group"], "lane2")
        self.write("candidate.sam", rows[0] * 2)
        self.assertIn("duplicate primary", self.run_cli(*args, status=2))
        self.write("reference.sam", rows[1])
        self.write("candidate.sam", rows[1])
        self.assertIn("no usable corrected UMI tags", self.run_cli(*args, status=2))

    def test_consensus_reports_error_calibration_and_missing_family(self):
        truth = self.write("truth.fasta", ">b\nAA\n>a\nAC\nGT\n")
        called = self.write("called.fq", "@a\nAG\nNT\n+\n++\n!5\n", compressed=True)
        args = ("consensus", "--truth", truth, "--called", called)
        report = self.run_cli(*args)
        self.assertEqual(report["called_bases"], 3)
        self.assertEqual(report["errors"], 1)
        self.assertEqual(report["error_rate"], 1 / 3)
        self.assertEqual(report["no_call_rate"], 0.5)
        self.assertEqual(report["missing_family_examples"], ["b"])
        first, second = report["calibration"]
        self.assertEqual(first["phred"], 10)
        self.assertEqual(first["calls"], 2)
        self.assertEqual(first["expected_error_rate"], 0.1)
        self.assertEqual(first["observed_error_rate"], 0.5)
        self.assertEqual(second["phred"], 20)
        self.assertEqual(second["observed_error_rate"], 0)
        self.assertIsNone(second["observed_phred"])
        self.run_cli(*args, "--max-error-rate", "0.3", status=1)
        self.run_cli(*args, "--max-no-call-rate", "0.4", status=1)
        self.write("called.fq", "@a\nACG\n+\nIII\n", compressed=True)
        self.assertIn("expected aligned", self.run_cli(*args, status=2))

    @unittest.skipUnless(sys.platform in {"linux", "darwin"}, "RSS units defined on macOS and Linux")
    def test_measure_isolates_scratch_and_reports_failure(self):
        reads = self.write("reads.fq", "@a\nAC\n+\nII\n@b\nGT\n+\nII\n")
        report = self.run_cli(
            "measure", "--reads", reads, "--temp-dir", self.root, "--",
            sys.executable, "-c",
            "import os, time; from pathlib import Path; "
            "Path(os.environ['TMPDIR'], 'scratch.bin').write_bytes(b'x' * 65536); "
            "time.sleep(0.08); print('workload stdout')",
        )
        self.assertEqual(report["input_reads"], 2)
        self.assertIsNone(report["processed_reads"])
        self.assertEqual(report["sampled_peak_scratch_apparent_bytes"], 65536)
        self.assertGreater(report["elapsed_seconds"], 0)
        self.assertGreater(report["peak_child_rss_bytes"], 0)
        self.assertEqual(list(self.root.iterdir()), [reads])
        failed = self.run_cli(
            "measure", "--read-count", "2", "--", sys.executable, "-c", "raise SystemExit(5)",
            status=1,
        )
        self.assertEqual(failed["exit_code"], 5)
        self.assertIsNone(failed["processed_reads"])


@unittest.skipUnless(os.environ.get("KIRA_UMI_VALIDATION_BIN"), "set KIRA_UMI_VALIDATION_BIN")
class NativeValidationTest(CliCase):
    def test_native_audit_checks_actual_roots_and_rejected_conflicts(self):
        native = os.environ["KIRA_UMI_VALIDATION_BIN"]
        observations = [("a", "AAA", "AAA"), ("a", "AAA", "AAA"), ("a", "AAT", "AAA"),
                        ("b", "AAA", "-"), ("b", "CCC", "CCC")]
        header = "@SQ\tSN:chr1\tLN:100\n@RG\tID:lane1\tSM:s\tLB:l\n"
        reference = self.write("reference.sam", header + "".join(
            ValidationTest.sam_row(f"r{i}", 0, raw, root)
            for i, (_, raw, root) in enumerate(observations)
        ))
        # Stale UB on input must never be used in place of the actual audit.
        candidate = self.write("candidate.sam", header + "".join(
            ValidationTest.sam_row(f"r{i}", 0, raw, "GGG").rstrip() + f"\tGX:Z:{gene}\tCB:Z:c\n"
            for i, (gene, raw, _) in reversed(list(enumerate(observations)))
        ))
        matrix = self.mex("truth", ["s:l:c"], ["b", "a"], [(1, 1, 1), (2, 1, 1)])
        audit = self.root / "audit.tsv"
        observed = self.root / "observed"
        subprocess.run([native, "count", "--count-profile", "cellranger", "--umi-tag", "UR",
                        "--stdin", candidate, "--umi-audit", audit, "--threads", "2",
                        "--memory-budget", "2048", "--max-entries", "1",
                        "--matrix-dir", observed, "--feature-type", "Gene Expression"], check=True)
        args = ("starsolo", "--reference-sam", reference, "--candidate-sam", candidate,
                "--reference-mex", matrix, "--candidate-mex", observed, "--candidate-audit", audit)
        report = self.run_cli(*args)
        self.assertEqual(report["read_umis"]["outcomes"], {"both_unassigned": 1, "corrected_match": 4})
        self.assertTrue(report["matrix"]["match"])
        original = audit.read_text()
        audit.write_text(original.replace("AAT\tAAA", "AAT\tAAT"))
        report = self.run_cli(*args, status=1)
        self.assertEqual(report["read_umis"]["outcomes"]["corrected_umi_mismatch"], 1)
        audit.write_text(original.replace("AAA\tAAA\t2", "AAA\tAAA\t3"))
        self.assertIn("extra observations", self.run_cli(*args, status=2))

    def test_native_consensus_on_known_families(self):
        native = os.environ["KIRA_UMI_VALIDATION_BIN"]
        truth = self.write("truth.fasta", ">complete\nACGT\n>incomplete\nAACG\n")
        complete_a = [
            "complete\tA\tAGGT\tIIII\n",
            "complete\tA\tACGT\tIIII\n",
            "complete\tA\tACGT\tIIII\n",
        ]
        complete_b = ["complete\tB\tACAT\tIIII\n"] * 3
        incomplete = ["incomplete\tA\tAACG\tIIII\n"] * 3
        header = "family\tstrand\tsequence\tquality\n"
        for mode, rows, called, no_call_rate in [
            ("simplex", complete_a + incomplete, 8, 0),
            ("duplex", complete_a + complete_b + incomplete, 3, 5 / 8),
        ]:
            source = self.write(f"{mode}.tsv", header + "".join(rows))
            output = self.root / f"{mode}.fq"
            subprocess.run([native, mode, "--stdin", source, "--stdout", output], check=True)
            report = self.run_cli(
                "consensus", "--truth", truth, "--called", output, "--max-error-rate", "0",
            )
            self.assertEqual(report["called_bases"], called)
            self.assertEqual(report["no_call_rate"], no_call_rate)
            self.assertEqual(report["errors"], 0)
            self.assertEqual(sum(row["calls"] for row in report["calibration"]), called)

    @unittest.skipUnless(sys.platform in {"darwin", "linux"}, "resource measurement requires Unix")
    def test_native_group_resource_report_and_read_partition(self):
        native = os.environ["KIRA_UMI_VALIDATION_BIN"]
        groups = {f"read{i}": "A" if i % 3 else "C" for i in range(90)}
        source = self.write("source.sam", "@SQ\tSN:chr1\tLN:100\n" + "".join(
            f"{name}\t0\tchr1\t10\t60\t1M\t*\t0\t0\tA\tI\tRX:Z:{base * 12}\n"
            for name, base in groups.items()
        ))
        output = self.root / "grouped.sam"
        report = self.run_cli(
            "measure", "--read-count", len(groups), "--",
            native, "group", "--stdin", source, "--stdout", output,
            "--partitions", "4", "--temp-dir", "{scratch}", "--qc-json", "{qc}",
        )
        self.assertEqual(report["processed_reads"], len(groups))
        self.assertGreater(report["peak_child_rss_bytes"], 0)
        self.assertGreater(report["reads_per_second"], 0)
        observed = {}
        for line in output.read_text().splitlines():
            if not line.startswith("@"):
                parts = line.split("\t")
                observed[parts[0]] = next(value for value in parts[11:] if value.startswith("MI:"))
        self.assertEqual(observed.keys(), groups.keys())
        families = {base: set() for base in ("A", "C")}
        for read, family in observed.items():
            families[groups[read]].add(family)
        self.assertEqual([len(ids) for ids in families.values()], [1, 1])
        self.assertNotEqual(families["A"], families["C"])


if __name__ == "__main__":
    unittest.main()
