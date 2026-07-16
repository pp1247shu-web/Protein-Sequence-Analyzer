"""Unit tests for the Protein Sequence Analyzer.

Run with:
    python -m unittest discover -s tests -v
"""

from __future__ import annotations

import os
import sys
import unittest

# Allow the tests to import main.py from the project root regardless of
# the directory the test runner is invoked from.
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

import main  # noqa: E402  (import after sys.path fix is intentional)


class TestValidateSequence(unittest.TestCase):
    """Tests for validate_sequence()."""

    def test_valid_sequence_returns_true(self) -> None:
        is_valid, invalid_chars = main.validate_sequence("MKTAYIAKQR")
        self.assertTrue(is_valid)
        self.assertEqual(invalid_chars, [])

    def test_lowercase_sequence_is_normalized_and_valid(self) -> None:
        is_valid, invalid_chars = main.validate_sequence("mktayiakqr")
        self.assertTrue(is_valid)
        self.assertEqual(invalid_chars, [])

    def test_invalid_characters_are_detected(self) -> None:
        is_valid, invalid_chars = main.validate_sequence("MKTXYZB")
        self.assertFalse(is_valid)
        self.assertEqual(invalid_chars, ["B", "X", "Z"])

    def test_empty_sequence_is_invalid(self) -> None:
        is_valid, invalid_chars = main.validate_sequence("")
        self.assertFalse(is_valid)
        self.assertEqual(invalid_chars, [])

    def test_numeric_and_symbol_characters_are_invalid(self) -> None:
        is_valid, invalid_chars = main.validate_sequence("MK7A@Y")
        self.assertFalse(is_valid)
        self.assertIn("7", invalid_chars)
        self.assertIn("@", invalid_chars)


class TestCountAminoAcids(unittest.TestCase):
    """Tests for count_amino_acids()."""

    def test_counts_are_correct(self) -> None:
        counts = main.count_amino_acids("AAGGT")
        self.assertEqual(counts, {"A": 2, "G": 2, "T": 1})

    def test_empty_sequence_returns_empty_dict(self) -> None:
        self.assertEqual(main.count_amino_acids(""), {})


class TestCalculatePercentages(unittest.TestCase):
    """Tests for calculate_percentages()."""

    def test_percentages_sum_to_one_hundred(self) -> None:
        counts = main.count_amino_acids("AAGGTT")
        percentages = main.calculate_percentages(counts, 6)
        # Rounding each individual percentage to 2 decimal places can
        # introduce a tiny cumulative drift, so we allow a small delta.
        self.assertAlmostEqual(sum(percentages.values()), 100.0, delta=0.1)

    def test_zero_length_returns_empty_dict(self) -> None:
        self.assertEqual(main.calculate_percentages({}, 0), {})


class TestCalculateMolecularWeight(unittest.TestCase):
    """Tests for calculate_molecular_weight()."""

    def test_single_glycine_weight(self) -> None:
        # A single Glycine residue plus one water molecule.
        expected = round(main.RESIDUE_WEIGHTS["G"] + main.WATER_MOLECULAR_WEIGHT, 2)
        self.assertEqual(main.calculate_molecular_weight("G"), expected)

    def test_weight_increases_with_length(self) -> None:
        short_weight = main.calculate_molecular_weight("AG")
        long_weight = main.calculate_molecular_weight("AGAGAG")
        self.assertGreater(long_weight, short_weight)


class TestClassifyAminoAcids(unittest.TestCase):
    """Tests for classify_amino_acids()."""

    def test_known_classification_counts(self) -> None:
        # D and E are the only acidic amino acids; K and R are basic.
        classification = main.classify_amino_acids("DEKR")
        self.assertEqual(classification["acidic"], 2)
        self.assertEqual(classification["basic"], 2)

    def test_aromatic_count(self) -> None:
        classification = main.classify_amino_acids("FWYAA")
        self.assertEqual(classification["aromatic"], 3)


class TestGenerateSummary(unittest.TestCase):
    """Tests for generate_summary()."""

    def test_most_and_least_frequent(self) -> None:
        counts = main.count_amino_acids("AAAGGT")
        summary = main.generate_summary(counts)
        self.assertTrue(summary["most_frequent"].startswith("A"))
        self.assertTrue(summary["least_frequent"].startswith("T"))

    def test_empty_counts_returns_not_applicable(self) -> None:
        summary = main.generate_summary({})
        self.assertEqual(summary["most_frequent"], "N/A")
        self.assertEqual(summary["least_frequent"], "N/A")


class TestGenerateReport(unittest.TestCase):
    """Tests for generate_report()."""

    def test_report_contains_key_sections(self) -> None:
        report = main.generate_report("MKTAYIAKQR")
        self.assertIn("PROTEIN SEQUENCE ANALYSIS REPORT", report)
        self.assertIn("Protein Length: 10 amino acids", report)
        self.assertIn("Approximate Molecular Weight", report)
        self.assertIn("Biochemical Classification", report)
        self.assertIn("Frequency Summary", report)


if __name__ == "__main__":
    unittest.main()
