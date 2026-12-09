# Round 9, reader B: Sections 7-10 and the appendix

Fresh reader (subagent), 2026-12-08. Read paper.tex sections 7-10 and the appendix against the data and
scripts; wrote its own scripts (now in `readers_scripts/readB/`: census_check.py, appendix_check.py, indep_coeffs.py,
holo_check.py, census_sample.py, late_check.py, v1_spot.py). No project file modified by the reader.
Dispositions are in proofs/review_findings.md, "# Review 9".

## Bottom line (reader's)

No mathematical error in Section 7; every identity, index, Sturm bound, eigenvalue, constant and threshold
checked is right. The proof of Theorem 1.1 (Section 8.4) covers all 447 rows. All appendix rows match the
data. Census numbers reproduce exactly from the CSVs except one (197 patterns with a 0 should be 196). One
overclaim in the abstract. Rest: wording, presentation, timing provenance.

## Findings

1. **Error.** Section 9.1 "Periods": "A 0 occurs in 197 of the patterns" -> **196**. In census_S8.csv the
   period-200 pattern of `1^1 2^4 4^-2 5^-1` is stored as the string `(length 200)`; its classes column
   (`+:102 -:98`) has no 0. batch_discover.py line 124 (`"0" in r["pattern"]`) counts the 0 of "200";
   census_S8_summary.log inherits it.
2. **Gap (data).** Same row (n1 = 51343): the proved period-200 pattern is not recorded in census_S8.csv.
3. **Overclaim.** Abstract: "finds the eventual sign pattern ... whenever no residue class is of polynomial
   growth without vanishing identically" is not proved (rem:dichotomy and rem:open(1) say the case in between
   is not excluded), and the procedure has caps (modulus 720, 2000 leaves, index 2e5; 13 census quotients
   end with U classes). Use the intro's conditional wording.
4. **Count.** rem:jyz: "the 29 of them whose pattern contains a 0" -> 28 of the 69 certified JYZ rows; the
   29th JYZ row with a 0 (`1^4 2^2 4^-2`) is not among the 69 (its zero classes are still proved in
   zero_proofs.csv).
5. **Typo.** rem:closest: 0.103747 -> 0.103749 (sqrt(31/180)/4 = 0.1037492); 0.103189 is 0.1031899.
6. **Unclear.** Section 9.1: "largest modulus M* is 1848 and the largest threshold is n1 = 4962380, for
   1^3 2^-1 3^1 5^-1": M* = 1848 belongs to `3^-5 5^3` (pattern +0-, period 3, 100 leaves); M* for the
   other is 30. Say M* is the lcm of the leaf moduli (it exceeds the cap 720).
7. **Incomplete.** "Late starts": correct for the 5224 quotients, but among the 23 with n1 > 30000 there
   are later known exceptions (29996 for `1^5 3^-1 4^-1 5^-1`, 24503 for `1^2 3^-1 4^-1 5^-1`, 15115 for
   `1^1 2^2 3^1 4^-3`) whose last exceptions are unknown. The sentence "numerical data to a few thousand
   terms would suggest a wrong pattern" checks for `2^2 3^-1 4^-2` and `1^1 3^-1 4^-1 5^4` (period 12 on
   [3000,6000], true period 3); for `2^1 3^1 4^-2 5^-2` the signs on [2000,5000] have no period <= 240 and on
   [5000,15060) follow period 20 with exceptions at n = 19 mod 20. Also Section 1.5 confines heuristic remarks
   to Section 10, but this sentence and "Many of these have an elementary explanation" are in Section 9.
8. **Unclear.** Abstract and intro omit gcd = 1 in "12896 quotients with d <= 5 and sum |e_d| <= 8"
   (13072 without it).
9. **Times.** Section 8.1 says times are "those of one run of repro/run_all.py"; exact_crt 812 s is the sum
   of five chunk logs (run_all reports 314 s); census 1033 s is from census_S8.log (run_all: 1046 s, 2263 s);
   holo_row144_components.log ends "done (197s)" while tab:comp says 38 s and comp:row144 "about 40 s each".
10. **Wording.** comp:holo1 step 3 "checks that each pair (A,B) consists of primitive characters":
    holo_identity.py does not test primitivity (characters are hard-coded primitive Kronecker symbols). It
    checks AB = chi12 on units, parity, (A,B) != (1,1), A=1 implies B=chi12, uvt | 864, sum_{A=1} x = 0.
11. **Wording.** comp:v1(b) "the certificate of (a) fails on the classes 5,7 mod 12": the program logs only
    that the certificate failed; the classes come from a hard-coded comment (ASYM). Not load-bearing.
12. **Wording.** Section 8.2 "an error in the assignment would have been detected unless two headers describe
    the same sequence" tacitly assumes the printed pattern is right to 1e4. Rephrase.
13. **Typo.** tab:row144 caption: straight double quotes render as two closing quotes.
14. **Hyperlinks.** Appendix table counter reset to \Alph without \theHtable: duplicate destinations
    table.1/table.2; "Table A" next to BHHK's "Table A.1" is confusing.
15. **Repository.** comp:exact(b) relies on review_neg_finite/exact_crt.py (imported by v1_removed.py);
    Section 8.5 cites files in review_* folders. Make sure these are in the public repository or move
    exact_crt.py into scripts/.

## Checked and found correct (reader's list, condensed)

- Section 7.3: group indices 3456, 9216, 288, 1728; Sturm bounds 576, 1152, 72, 432; Gordon-Hughes-Newman
  conditions 24, 192; Ligozat orders >= 0, character chi_{-4}; four Eisenstein pairs and T5/T7/T11/T13
  eigenvalues; tab:eis2; Theorem 1.2(a) by hand; Theorem 1.2(a),(b) and both sign patterns with own code to
  n <= 6000; lem:W and the y_t identities; u(nu) to nu = 4; lem:row144struct case analysis; constants
  9/pi^2, 2/5^{1/3}, 2/7^{1/3}, 1.2228; thresholds 39.69, 112.25, 55.67, 19.64; rho_3 <= 0.4705; n >= 28;
  the bound on b(D) for n <= 6000; holo_row144.py (81 primes, coefficient bound 80, index 999920).
- Section 8.4: 441 = 372 + 69; 78 = 50 + 28; the six FAILED rows are cases 2-4; largest n0 6626 / 6454;
  (r,s) pairs 429/12/1/1; 172 and 141; check_signs.py; 190 digits.
- Section 9 census (own script): 12896 (13072 without gcd); statuses 5048/5224/23/2312/276/13; H and U
  disjoint; no ? or too fine; weights, periods, n1 max 4962380, M* max 1848; 131 Table A.1 rows (128 match),
  4 arXiv rows; 1291/132/1159; 604/324/123/79/29; 1111/48/30; the four examples; the 13 U quotients
  (e5 in {-1,-2}, classes mod 25 or 75); every quotient uses (1/4,1); discover_table.csv vs census_S8.csv
  agree on all 135 common rows.
- Independent exact coefficients: `2^1 3^1 4^-2 5^-2` to 16000 (last exception 15059); `2^2 3^-1 4^-2`
  9514; `1^1 3^-1 4^-1 5^4` 8824; six purely periodic examples; first/last violations of 80 census rows and
  20 partial rows.
- prop:discover (a) 441 matches and the six others, (b) all 21 rows.
- Section 10: tab:v1 entries, weights; rows 6, 7, 8, 14, 21 recomputed; prop:v1 (1..32261, 32261 = 5 mod 12;
  73183, 86169, 86181; n0 92/130/653); 468 = 447 + 21; the intro's two rates.
- Appendix: all 375 + 72 rows on order, P, pattern, w, method, (r,s), n0; zero residues of all 79 zero
  rows; earlier-proof column vs Section 1.1.

## Not checked (reader's list)

Theory of Sections 2-6 and the internals of zero_proof.py / certify*.py; review_neg_finite/exact_crt.py
(the "18 primes near 2^62" description); literature theorem numbers; transcription against the BHHK PDFs;
cusp-component Hecke data (taken from logs); none of the project's own programs rerun; census checked from
its CSVs plus samples, not recomputed in full.
