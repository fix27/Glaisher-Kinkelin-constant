#!/usr/bin/env python3
"""Unit tests for scripts/analyze_digits.py (OEIS-style digit statistics)."""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_ROOT = _HERE.parent
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))
if str(_ROOT) not in sys.path:
    sys.path.insert(0, str(_ROOT))

from scripts import analyze_digits  # noqa: E402
from verification.certificate import KNOWN_PREFIX  # noqa: E402


def _is_prime_small(value: int) -> bool:
    if value < 2:
        return False
    if value % 2 == 0:
        return value == 2
    divisor = 3
    while divisor * divisor <= value:
        if value % divisor == 0:
            return False
        divisor += 2
    return True


class AnalysisHelperTests(unittest.TestCase):
    def test_split_digits(self) -> None:
        all_digits, frac = analyze_digits.split_digits("1.2824")
        self.assertEqual(all_digits, "12824")
        self.assertEqual(frac, "2824")
        with self.assertRaises(ValueError):
            analyze_digits.split_digits("2.2824")
        with self.assertRaises(ValueError):
            analyze_digits.split_digits("1.28x4")

    def test_first_occurrences_on_known_prefix(self) -> None:
        all_digits, _ = analyze_digits.split_digits("1." + KNOWN_PREFIX)
        positions = analyze_digits.first_occurrence_positions(all_digits, range(10))
        self.assertEqual(
            positions,
            {0: 12, 1: 1, 2: 2, 3: 18, 4: 5, 5: 22, 6: 14, 7: 7, 8: 3, 9: 10},
        )

    def test_earls_first_two_on_known_prefix(self) -> None:
        _, frac = analyze_digits.split_digits("1." + KNOWN_PREFIX)
        terms = analyze_digits.earls_terms(frac, max_n=2)
        self.assertEqual([item["position"] for item in terms], [7, 14])
        self.assertIsNone(
            analyze_digits.earls_terms("023456789", max_n=1)[0]["position"]
        )

    def test_find_occurrences_overlapping(self) -> None:
        self.assertEqual(analyze_digits.find_occurrences("aaaaa", "aa"), [1, 2, 3, 4])
        self.assertEqual(analyze_digits.find_occurrences("abc", "zz"), [])

    def test_last_new_ngrams_complete_and_incomplete(self) -> None:
        rows = analyze_digits.last_new_ngrams("0123456789", max_n=2)
        self.assertTrue(rows[0]["complete"])
        self.assertEqual(rows[0]["last_string"], "9")
        self.assertEqual(rows[0]["end_position"], 10)
        self.assertEqual(rows[0]["start_position"], 10)
        self.assertFalse(rows[1]["complete"])
        self.assertEqual(rows[1]["seen"], 9)
        self.assertIsNone(rows[1]["last_string"])

    def test_digit_counts_and_chi_square(self) -> None:
        fraction = "0123456789" * 10
        counts = analyze_digits.digit_counts_for_prefix(fraction, 100)
        self.assertEqual(counts, [10] * 10)
        self.assertAlmostEqual(analyze_digits.chi_square_uniform(counts), 0.0)
        self.assertAlmostEqual(analyze_digits.chi_square_sf_df9(0.0), 1.0)
        self.assertAlmostEqual(
            analyze_digits.chi_square_sf_df9(14.0), 0.122325, places=6
        )

    def test_prime_length_scan_small(self) -> None:
        # 1282427 and 1282427129 are the A118420 terms L=7 and L=10.
        found = analyze_digits.scan_prime_lengths(
            "1282427129", 10, probable_predicate=_is_prime_small
        )
        self.assertEqual(found, [7, 10])

    def test_listed_prime_lengths_with_flint(self) -> None:
        try:
            results = analyze_digits.check_listed_prime_lengths(
                "1" + KNOWN_PREFIX, lengths=[7, 10, 18]
            )
        except RuntimeError as exc:
            self.skipTest(str(exc))
        self.assertTrue(all(item["is_prime"] for item in results))
        self.assertTrue(all("proved" in item["method"] for item in results))


class CanonicalAnalysisTests(unittest.TestCase):
    def test_canonical_2000000_patterns_if_present(self) -> None:
        cert_path = _ROOT / "A_2000000_certified.txt"
        digits_path = _ROOT / "A_2000000_digits.txt"
        if not cert_path.is_file() or not digits_path.is_file():
            self.skipTest("canonical 2,000,000-digit artifacts are not present")
        fraction = analyze_digits.load_fraction(digits_path)
        self.assertEqual(len(fraction), 2_000_000)
        all_digits = "1" + fraction

        positions = analyze_digits.first_occurrence_positions(all_digits, range(10))
        self.assertEqual(
            tuple(positions[n] for n in range(10)),
            analyze_digits.KNOWN_A229193,
        )

        earls = analyze_digits.earls_terms(fraction, max_n=6)
        self.assertEqual(
            [item["position"] for item in earls],
            [7, 14, 2264, 1179, 411556, 1551346],
        )

        for needle in analyze_digits.SPECIAL_STRINGS:
            self.assertEqual(analyze_digits.find_occurrences(fraction, needle), [])
            self.assertEqual(analyze_digits.find_occurrences(all_digits, needle), [])

        last_rows = analyze_digits.last_new_ngrams(all_digits, max_n=6)
        self.assertEqual(
            [row["last_string"] for row in last_rows],
            ["5", "98", "478", "9192", "11862", None],
        )
        self.assertEqual(
            [row["end_position"] for row in last_rows],
            [22, 495, 8268, 100426, 1098342, None],
        )
        self.assertEqual(
            [row["seen"] for row in last_rows],
            [10, 100, 1000, 10000, 100000, 864368],
        )
        self.assertTrue(all(row["complete"] for row in last_rows[:5]))
        self.assertFalse(last_rows[5]["complete"])

        freq = analyze_digits.digit_frequency_table(fraction)
        self.assertEqual([row["exponent"] for row in freq], [1, 2, 3, 4, 5, 6])
        self.assertEqual(freq[0]["counts"], [0, 2, 4, 0, 1, 0, 0, 1, 1, 1])
        self.assertAlmostEqual(freq[4]["chi2"], 4.0514, places=4)
        self.assertAlmostEqual(freq[4]["p_value"], 0.907997, places=6)
        self.assertEqual(
            freq[5]["counts"],
            [100068, 99727, 99636, 99899, 100596,
             100077, 100112, 99797, 100268, 99820],
        )
        self.assertAlmostEqual(freq[5]["chi2"], 7.4097, places=4)
        self.assertAlmostEqual(freq[5]["p_value"], 0.594542, places=6)

        # Independently confirm every counts column in A_2000000_digit_counts.md.
        expected_columns = {
            10: [0, 2, 4, 0, 1, 0, 0, 1, 1, 1],
            100: [11, 9, 16, 8, 8, 5, 12, 12, 11, 8],
            1000: [96, 102, 93, 100, 99, 94, 96, 114, 108, 98],
            10000: [999, 1033, 992, 1016, 955, 979, 988, 1067, 1031, 940],
            100000: [9890, 9928, 9977, 10055, 10043, 10034, 10121, 9998, 9999, 9955],
            1000000: [
                100068, 99727, 99636, 99899, 100596,
                100077, 100112, 99797, 100268, 99820,
            ],
            1500000: [
                150355, 149816, 149602, 149873, 150161,
                149992, 150530, 149650, 150601, 149420,
            ],
            2000000: [
                200566, 199540, 199284, 199937, 200246,
                199848, 200229, 199804, 200929, 199617,
            ],
        }
        for length, expected in expected_columns.items():
            counts = analyze_digits.digit_counts_for_prefix(fraction, length)
            self.assertEqual(counts, expected, f"digit counts at prefix {length}")
        chi2 = analyze_digits.chi_square_uniform(expected_columns[2000000])
        self.assertAlmostEqual(chi2, 11.1639, places=4)
        self.assertAlmostEqual(analyze_digits.chi_square_sf_df9(chi2), 0.264639, places=6)

    def test_canonical_a118420_scan_to_1992_if_present(self) -> None:
        digits_path = _ROOT / "A_2000000_digits.txt"
        if not digits_path.is_file():
            self.skipTest("canonical 2,000,000-digit artifacts are not present")
        fraction = analyze_digits.load_fraction(digits_path)
        try:
            found = analyze_digits.scan_prime_lengths("1" + fraction, 1992)
        except RuntimeError as exc:
            self.skipTest(str(exc))
        self.assertEqual(found, [7, 10, 18, 64, 71, 527, 1992])


if __name__ == "__main__":
    unittest.main(verbosity=2)
