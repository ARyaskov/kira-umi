"""Regression tests for the external family comparisons."""

import unittest

from differential_fgbio import check_representatives, duplex_reads, single_reads
from differential_membership import compare_membership, family_membership
from differential_umi_tools import expected_membership, fixture


class ReadMembershipTests(unittest.TestCase):
    def setUp(self):
        self.reads = [("one", 0), ("two", 0), ("three", 0)]
        self.rows = list(zip(self.reads, ["a", "a", "b"]))

    def test_arbitrary_family_labels_and_input_order(self):
        expected = family_membership(self.rows, self.reads)
        renamed = list(zip(self.reads, ["19", "19", "7"]))
        compare_membership(
            family_membership(reversed(renamed), self.reads), expected, "renamed and shuffled"
        )

    def test_rejects_dropped_and_repeated_reads_with_the_same_umi(self):
        for altered in (self.rows[1:], self.rows[:1] + self.rows):
            with self.subTest(altered=altered), self.assertRaisesRegex(AssertionError, "inventory"):
                family_membership(altered, self.reads)

    def test_same_total_with_a_different_assignment_fails(self):
        moved = list(zip(self.reads, ["a", "b", "b"]))
        with self.assertRaisesRegex(AssertionError, "family membership"):
            compare_membership(
                family_membership(moved, self.reads),
                family_membership(self.rows, self.reads),
                "different family",
            )

    def test_detects_wrong_molecule_count(self):
        merged = list(zip(self.reads, ["a", "a", "a"]))
        with self.assertRaisesRegex(AssertionError, "molecule count"):
            compare_membership(
                family_membership(merged, self.reads),
                family_membership(self.rows, self.reads),
                "lost molecule",
            )

    def test_checks_ungrouped_reads_from_reference_clusters(self):
        reads = fixture({b"ACGT": 2, b"TGCA": 3})
        expected, excluded = expected_membership([[b"TGCA"]], reads)
        self.assertEqual(excluded, [("read-0-0", 0), ("read-0-1", 0)])
        self.assertEqual(len(expected[0][0][1]), 3)
        rows = [((name, 0), "a") for name, _ in reads]
        with self.assertRaisesRegex(AssertionError, "reads without a family"):
            family_membership(rows, [key for key, _ in rows], exclude=excluded)

    def test_rejects_a_missing_mate_and_swapped_duplex_strands(self):
        keys = [("a", 64), ("a", 128), ("b", 64), ("b", 128)]
        rows = list(zip(keys, ["1/A", "1/A", "1/B", "1/B"]))
        with self.assertRaisesRegex(AssertionError, "inventory"):
            family_membership(rows[:-1], keys, duplex=True)
        hidden_swap = list(zip(keys, ["2/B", "2/B", "2/A", "2/A"]))
        with self.assertRaisesRegex(AssertionError, "family membership"):
            compare_membership(
                family_membership(hidden_swap, keys, duplex=True),
                family_membership(rows, keys, duplex=True),
                "swapped strand",
            )

    def test_rejects_an_incorrect_representative_with_the_same_family_size(self):
        observed = [(("read-1-other", 0),)]
        expected = [(("read-1-best", 0),)]
        with self.assertRaisesRegex(AssertionError, "native representatives"):
            check_representatives(
                expected, observed, {"fgbio": {expected[0][0]}, "native": {expected[0][0]}},
                (1,), "quality",
            )

    def test_fgbio_fixture_has_unique_quality_winners_and_complete_pairs(self):
        reads, winners, _ = single_reads()
        high_coverage = {(name, 0) for name, _, _, _, _, quality in reads if quality == 41}
        self.assertEqual(high_coverage, winners["fgbio"] & winners["native"])
        self.assertTrue(winners["fgbio"] - winners["native"])
        pairs, groups = duplex_reads()
        self.assertEqual(len(pairs), 14)
        self.assertEqual(len(groups), 3)
        self.assertEqual(
            sorted(len(keys) for group in groups for _, keys in group), [2, 2, 4, 6]
        )


if __name__ == "__main__":
    unittest.main()
