"""Review 6 scratch: run scripts/validate_neg.check on table rows not in the author's list, at several (r, s).
Usage: python -P run_validate.py"""
import sys
from fractions import Fraction as Fr
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "scripts"))
import validate_neg  # noqa: E402  (sets 500-bit precision)

ROWS = [
    "1^6 2^-4 3^-3 4^1 5^-1",     # w = -1/2, nu = 3/2 (m = 1, sin < 0), main k = 2, 3
    "1^8 2^-6 3^-7 4^-1 5^1",     # w = -5/2, nu = 7/2 (m = 3, sin < 0), main k = 2, 3
    "1^7 2^-7 3^-10 4^-2 5^3",    # w = -9/2, nu = 11/2 (m = 5, sin < 0), main k = 2, 3
    "1^3 2^2 3^-6 4^-9 5^-5",     # w = -15/2, nu = 17/2 (m = 8, sin > 0), the n0 = 15811 row
    "1^3 2^-4 3^-2 5^-10",        # w = -13/2, nu = 15/2 (m = 7, sin < 0)
    "1^2 2^-6 3^-8 4^4",          # w = -4, kreq > kmain subclasses
]
for rr, ss in [(Fr(1, 4), Fr(1)), (Fr(1, 2), Fr(2)), (Fr(1, 8), Fr(1, 2))]:
    print(f"--- r={rr} s={ss}", flush=True)
    for s in ROWS:
        validate_neg.check(s, [7, 20, 100, 400, 1500], rr, ss)
