"""Regression checks for the v1 table comparison, cusp search and integer cutoff.

Run from the repository root with python -P repro/check_regressions.py -v.
The 'signs' and 'v1' steps of run_all.py separately check the revised and omitted rows.
"""
import csv
import sys
import unittest
from collections import Counter
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
sys.path.insert(0, str(ROOT / "scripts"))

from certify_neg_finite import RowNeg  # noqa: E402
from certify_pos import RowPos  # noqa: E402
from discover import discover  # noqa: E402
from signs import parse_row, pat_str, sgn  # noqa: E402
from verify_indep import coeffs_recurrence, sigma_list  # noqa: E402


class RegressionTests(unittest.TestCase):
    def read_table(self, name, count):
        with (DATA / name).open(encoding="utf-8", newline="") as f:
            rows = list(csv.DictReader(f))
        by_row = {r["row"]: r for r in rows}
        self.assertEqual(len(rows), count, name)
        self.assertEqual(len(by_row), count, f"duplicate row in {name}")
        return by_row

    def test_v1_patterns(self):
        original = self.read_table("v1_patterns.csv", 468)
        revised = self.read_table("predict_v2025.csv", 447)
        omitted = self.read_table("v1_removed.csv", 21)
        for table, tag in [(original, "v1"), (revised, "v2025")]:
            rows = (DATA / f"rows_pdf_{tag}.txt").read_text(encoding="utf-8").splitlines()
            headers = (DATA / f"headers_pdf_{tag}.txt").read_text(encoding="utf-8").splitlines()
            self.assertCountEqual(table.keys(), rows)
            self.assertCountEqual({r["pattern"] for r in table.values()}, headers)
        self.assertEqual(original.keys() - revised.keys(), omitted.keys())
        self.assertTrue(revised.keys() <= original.keys())

        # The v1 step recomputes first violations for the omitted quotients,
        # including one at n=32261. Check that it used the printed v1 headers.
        for row, r in omitted.items():
            self.assertEqual(original[row]["pattern"], r["v1_pattern"], row)
            self.assertEqual(original[row]["page"], r["v1_page"], row)
        omitted_failures = sum(bool(r["first_violation"]) for r in omitted.values())
        self.assertEqual(omitted_failures, 18)

        # Independently expand through one period of every retained quotient.
        changes = Counter()
        limit = max(len(r["pattern"]) for r in revised.values())
        sigma = sigma_list(limit)
        for row, r in revised.items():
            old, new = original[row]["pattern"], r["pattern"]
            a = coeffs_recurrence(parse_row(row), limit, sigma)
            signs = pat_str(map(sgn, a))
            self.assertEqual(signs[:len(new)], new, row)
            if old == new:
                continue
            self.assertEqual(original[row]["page"], "19", row)
            self.assertEqual(len(old), len(new), row)
            first = next((i for i, sign in enumerate(signs) if sign != old[i % len(old)]), None)
            self.assertIsNotNone(first, row)
            changes[old, new, first] += 1
            print(f"{row:25}  {old} -> {new}   a({first}) = {a[first]}")
        self.assertEqual(changes, {("+0+", "+-+", 1): 9, ("+0-", "+-0", 1): 3,
                                   ("+++0", "+++-", 3): 5, ("++00+", "++--+", 2): 1})
        self.assertEqual(sum(changes.values()) + omitted_failures, 36)

    def test_level_seven(self):
        # The only divisor of L = 7 supporting a principal term is 7 itself.
        result = discover("1^1 7^-1")
        self.assertEqual(result["status"], "eventually periodic")
        self.assertEqual((result["period"], result["pattern"]), (7, "+--00+0"))
        self.assertEqual((result["first_violation"], result["last_violation"]), (12, 12))
        self.assertLessEqual(result["n1"], result["exact_to"])
        a = coeffs_recurrence(((1, 1), (7, -1)), 2000, sigma_list(2000))
        signs = pat_str(map(sgn, a))
        self.assertEqual([n for n, sign in enumerate(signs) if sign != result["pattern"][n % 7]], [12])

    def test_integer_cutoff(self):
        for cls, row in [(RowPos, "1^1 7^-1"), (RowNeg, "1^1 2^-4")]:
            for cutoff in (0, -1, True, 1.75, Fraction(7, 4)):
                with self.subTest(row=row, cutoff=cutoff):
                    with self.assertRaisesRegex(ValueError, "positive integer"):
                        cls(row, cutoff)
        # At K0 = 7/4 the bound using K0 + 1 would miss the faster k = 2 term.
        self.assertEqual(RowNeg("1^1 2^-4", 1).groups[0][0], Fraction(1, 24))
        groups = RowNeg("1^1 2^-4", 2).groups
        self.assertEqual([rate_squared for rate_squared, _ in groups],
                         [Fraction(7, 96), Fraction(1, 24)])


if __name__ == "__main__":
    unittest.main()
