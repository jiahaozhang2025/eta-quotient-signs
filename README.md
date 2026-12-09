# Eta-quotient periodic sign patterns (Bringmann–Han–Heim–Kane, Table 1)

Started 2026-12-06. Goal: settle open cases of the conjectures in Appendix A, Table 1 of
K. Bringmann, G.-N. Han, B. Heim, B. Kane, *Periodic sign changes for weakly holomorphic η-quotients*
(Int. J. Number Theory 21 (2025), no. 9, 2111–2139, doi:10.1142/S1793042125501027 — confirmed via Crossref;
arXiv:2409.07164 has only v1).

Notation: a row `1^a 2^b 3^c 4^d 5^e` is F(q) = f1^a f2^b f3^c f4^d f5^e = Σ C(n) qⁿ with f_d = (q^d;q^d)_∞.
The conjecture says sgn C(n) depends only on n mod P, with the listed pattern for n ≡ 0, 1, …, P−1.

## Status (2026-12-07; rounds 8 and 9 added 2026-12-08)

**Author details and supplement (2026-12-09).**
- The author is Jiahao Zhang, sole author, with no affiliation.
- The AI-use paragraph names Claude Opus 5.5, used through Claude Code.
- A Funding section says the work received no funding.
- The row tables moved out of the paper into `writeup/supplement.pdf`, as Tables S1 and S2.
- The paper is now 40 pp and the supplement 11 pp.

**Round 9 (2026-12-08): pre-submission read.**
- Three fresh readers checked the whole paper: the mathematics of §§1–6, §§7–10 with the appendix and the census
  against the data, and an editor's read. Their reports are in `review_round9/`.
- No mathematical error was found. One census count was wrong (197 → 196, a counting bug on a truncated pattern
  string), and the abstract overclaimed.
- Everything was fixed, apart from the author-only items. The paper was then 51 pp. Details are in
  `proofs/review_findings.md` (Review 9) and `writeup/NOTES.md` ("Round 9").

**Round 8 (2026-12-08).**
- New theory: the dichotomy for classes without a main group, and polynomial growth of subexponential classes.
- Discovery mode (`scripts/discover.py`): finds the eventual pattern from the exponents alone. It gets 441 of the 447
  listed patterns and the true patterns of the 18 false v1 rows.
- A census of 12896 quotients (`data/census_S8*`).
- An independent checker written from the paper alone (`verify_independent/`) found no error.
- A referee pass on the new material (`review_round8/`) found no error that changes a claim.
- Details are in `writeup/NOTES.md` ("Round 8") and `proofs/review_findings.md` (Review 8).

**Bottom line.** The current table has 447 conjectures. 72 are proved (Jin–Yao–Zhou) and 375 were open.
**All 375 now have unconditional proofs.** The literature check (`proofs/literature.md`) found that three of them were
already proved elsewhere: `1^4 2^4 3^-2` (BHHK, arXiv:2410.11318, Thm 1.3), and `1^2 5^-3` and `1^9 3^-9` (Huang–Huber–
McLaughlin–Wang–Xu–Ye, arXiv:2507.16644, Thm 1.2(7), (8)). So **372 are new**; for those three ours are second proofs. Every part has had an independent adversarial review (six in all), and
none found a gap. No cited exact formula is used any more: the proofs rest on Cauchy's formula, the transformation law
of η, standard Bessel facts (DLMF), the theorems cited in `holomorphic_residues.md`, and exact computation.
- **Weight ≤ −1/2 (199 rows):** finite Farey dissection extended to negative weight (`proofs/method_neg_finite.md`,
  `scripts/certify_neg_finite.py`, `data/certify_w_neg_finite.csv`).
  - Does *not* use Zuckerman. Thresholds are n₀ ≤ 6454 (median 292 over the 199 open rows; 287 with the 26 JYZ controls), below the exact check to 10⁴. The 26 JYZ rows of
    this weight also certify, as a control.
  - Reviewed, no gap (review 6, 2026-12-07). One latent batch-note bug and five minor points were fixed, and the
    batch was rerun.
  - The earlier certificates by the automated explicit circle method (`proofs/method.md`, `scripts/certify.py`,
    n₀ ≤ 522) used Zuckerman's exact formula. They remain as a cross-check (review 1, no gap).
- **Weight ≥ 0 (173 rows):** finite Farey dissection with explicit error bounds, generalizing BHHK §5
  (`proofs/method_pos.md`, `scripts/certify_pos.py`).
  - Does *not* use Zuckerman. Thresholds are n₀ ≤ 6626, below the exact check to 10⁴.
  - Reviewed (review 3): no gap in any certificate. One latent hole was fixed; no certificate changed.
- **3 rows with holomorphic (polynomial-growth) residue classes** (`proofs/holomorphic_residues.md`):
  - `1^5 2^2 3^-3`: on n ≡ 2, 5 (mod 6) the restriction is exactly an Eisenstein series.
  - `1^2 2^1 3^-2 4^2`: on n ≡ 2, 5 (mod 6), a(n) = ∓(r₃(N)/24 + r₃(N/9)/8) with N = 4n+1; the sign comes from
    Legendre's three-square theorem.
  - Both identities are proved by a Sturm-type argument (`scripts/holo_identity.py`) and reviewed, no gap (review 4).
  - `1^4 2^4 3^-2`: an exact Hecke decomposition into 4 Eisenstein and 6 cuspidal eigencomponents, plus Deligne's
    bound, gives n₀ = 29; checked exactly to n = 250000 (`scripts/holo_row144.py`). Reviewed, no gap (review 5).
- **Zero residues (all 79 rows that have them):** proved exactly by a modular-forms argument (`proofs/zero_residues.md`,
  `scripts/zero_proof.py`); reviewed, no gap (review 2).

The full list is in `proofs/certified_rows.md`. All 447 rows hold for n ≤ 10⁴ (computer-checked twice, by FLINT and by an independent multimodular CRT computation, `scripts/exact_crt_all.py`).

**Write-up (2026-12-08):** a complete local draft paper is in `writeup/paper.pdf` (source `paper.tex`), refereed once by an independent agent (`proofs/review_findings.md`, Review 7). Open decisions and
the check results are in `writeup/NOTES.md`. Nothing has been shared or submitted.

1. **Two versions of the table.** arXiv v1 (11 Sep 2024) has 468 rows. The version on G.-N. Han's web page
   (PDF dated 21 May 2025, `han_version/p122signch.pdf`; Han's list attaches it to the IJNT article, so very likely the
   journal text) has 447 rows:
   21 v1 rows were removed and 4 headers corrected (3/+0+ → +−+, 3/+0− → +−0, 4/+++0 → +++−, and so on).
   It adds the sentence "We verified these conjectures up to order q^200000."
   **The 21 removed rows are settled (2026-12-08; `scripts/v1_removed.py`, `data/v1_removed.{csv,log}`; paper
   Prop 8.2).** Each row was checked under its v1 header, read off the rendered v1 PDF; the 13 HTML headers agree.
   - 18 are false as printed. Their first counterexamples range from n = 1 to n = 32261; two exact methods agree.
   - 3 are true and proved: `2^-1 3^-1 4^2` (+0+, n₀ = 92), `1^-1 3^3 4^-1` (+++0, n₀ = 130) and `1^-4 2^10 4^-5`
     (+++0, n₀ = 653), each with its zero classes.
   - `1^-1 2^6 3^-2 4^-5 5^-2` obeys its v1 header up to n = 32260 and fails at 32261. Its signs follow ++-- for all
     n ≥ 73184: certified for n ≥ 86169 and checked exactly below that.
   - The earlier notes ("12 not periodic", "six not fully classified") are superseded.
2. **The 2025 table is consistent.** *Computer-checked:* all 447 rows match their listed patterns exactly for
   0 ≤ n ≤ 10⁴ (`data/rows_v2025_10000.csv`).
3. **Already proved.** J. Jin, O.X.M. Yao, S. Zhou, arXiv:2609.35893 (27 Sep 2026) prove 72 rows
   (`data/jyz_proved.txt`; all 72 are in the 2025 table with the same patterns). One of them, `1^1 2^-2 3^-3`,
   was first proved by B. Kane and M. Sharma, arXiv:2606.16213. BHHK themselves prove three other patterns
   (Theorems 1.1, 1.3, 1.4: f1/f5², f1f2²/f4³, f1⁹/f3⁵), which are not in Table 1.
4. **Circle-method machinery** (`scripts/zuckerman.py`). These are the principal parts of F at every cusp h/k,
   from the transformation of 1/(q;q)_∞ (Apostol, Thm 5.1) applied to each f_d. Summed over k (Zuckerman's
   exact formula for weight ≤ 0, as stated in BHHK Thm 2.2), they reproduce the exact integer coefficients.
   This is *computer-checked* for p(n), f1/f5² (including its exact zeros) and f1/(f2²f3³).
5. **Asymptotic prediction** (`scripts/predict.py`, `data/predict_v2025.csv`). For each residue, it takes the
   sign of the fastest-growing cusp term group that does not vanish there. This is *conjectural*: it is an
   asymptotic heuristic, not a proof. It agrees with the listed pattern for 441 of 447 rows. The exceptions:
   - 4 rows are holomorphic at every cusp (3 proved by JYZ; 1 open: `1^4 2^4 3^-2`);
   - 2 open rows have residues n ≡ 2 (mod 3) with only polynomially growing coefficients:
     `1^5 2^2 3^-3`, `1^2 2^1 3^-2 4^2`.

   The smallest gap between the top two growth rates is 0.007, for `1^-2 2^7 3^-1 4^-4 5^1`. Its prediction
   still agrees, but it is the row most at risk beyond 2·10⁵.
6. **Open rows by proof route** (w = weight = Σe/2; "has0" = the pattern contains identically-zero residues):

   | weight | zeros in pattern | dominant cusp class | open rows |
   |---|---|---|---|
   | w ≤ −1/2 | none | single | 145 |
   | w ≤ −1/2 | none | tie of two | 17 |
   | w ≤ −1/2 | has 0 | single / tie | 28 / 9 |
   | w = 0 | none / has 0 | single | 46 / 5 |
   | w > 0 | none | single / tie | 115 / 2 |
   | w > 0 | has 0 | single / tie | 5 / 3 |

   The 162 rows with w ≤ −1/2 and no zeros are the first target. For them, Zuckerman's formula converges
   absolutely with the trivial Kloosterman bound, so the BHHK §3 argument can be automated:
   main term from the dominant cusp group, explicit error bound, a threshold N0, and an exact check below N0.
7. **Certificates for the w ≤ −1/2, zero-free family** (`scripts/certify.py`, `scripts/batch_certify.py`,
   `data/certify_w_neg.csv`, log `data/certify_w_neg.log`):
   - **All 162 open rows certify.** Thresholds n₀ range from 12 to 522 (median 40); the largest is
     `1^1 2^-5 3^-6 4^-3 5^5` (n₀ = 522). The exact check for n ≤ 10⁴ covers every n below n₀.
   - The 13 Jin–Yao–Zhou rows of the same type also certify, which is a consistency check.
   - The runs take about 100 s in total.
   - Main terms can be ties between cusps of different k. Where a tie cancels exactly (for example k = 1 and
     k = 4 for `1^-1 2^1 3^3 4^-4 5^-2` at n ≡ 0, 3 mod 4), the exact cyclotomic test proves the cancellation
     and the next group decides the sign.
   - *Consistency check (not part of the proof):* `scripts/selfcheck.py` compares a(n) with the certificate's
     main term at about 4,000 sample n ≤ 10⁴ and finds |a(n) − main| ≤ Err(N) everywhere. At its worst, the true
     error is 99.6% of the bound: there one slower term carries the whole error and bound (U) is asymptotically
     sharp, so the accounting is tight, not loose.
   - **Independent adversarial review (2026-12-06): no gap found** (`proofs/review_findings.md`).
     - It made four minor fixes: the normalization wording in method.md §2, a rigorous max over Arb balls,
       provenance of the printed patterns, and pattern assertions in the batch scripts.
     - After the fixes the batches were rerun, and all n₀ are unchanged.
8. **Zero residues** (`scripts/zero_proof.py`, `scripts/batch_zero.py`, `data/zero_proofs.csv`,
   `proofs/zero_residues.md`):
   - **All 79 rows with zeros have every zero residue class proved identically zero** (50 open, 29 JYZ).
   - Method:
     1. G_r is modular on an explicit Γ₀(M) ∩ Γ₁(Q). The translates' multipliers are checked equal on Schreier
        generators.
     2. Its principal parts vanish at every cusp, by an exact cyclotomic test.
     3. A level-1 valence argument plus a short coefficient check finishes the proof.
   - The groups have index 24 to 55 296, and all rows run in about 2 minutes.
   - Together with item 7, this completes the 37 open rows of weight ≤ −1/2 that have zeros.

## Not verified / caveats
- The table was transcribed from pdftotext output of the two PDFs, with fused tokens parsed by a backtracking
  parser. **Row-to-pattern provenance** (`data/pattern_provenance.csv`):
  - 368 rows carry the same header as in the v1 HTML transcription;
  - the other 79 were checked by eye against the rendered 2025 PDF (pp. 19–23, `render/v25*`).
  All 447 agree with the pattern the exact data obey.
- The weight ≤ −1/2 rows no longer rely on Zuckerman's formula (`proofs/method_neg_finite.md`). The older,
  Zuckerman-based certificates (`method.md`) are kept only as a cross-check.
- The "journal version" identification of Han's PDF is an inference: his publication list attaches it to the IJNT
  article, but the publisher's page could not be opened.
- Literature check of 2026-12-07 in `proofs/literature.md`. It was a sample of arXiv, not exhaustive. MathSciNet,
  zbMATH and a full scan of the Oct–Dec 2026 listings were not done.

## Files
The git repository leaves out the material by other authors: `source_2409.07164v1.pdf`, `source.txt`,
`han_version/` and `render/` (see `.gitignore`). They stay on the local machine; arXiv:2409.07164v1 and the PDF on
G.-N. Han's web page are the public sources.

| Path | What |
|---|---|
| `source_2409.07164v1.pdf`, `source.txt` | arXiv v1 and its pdftotext -layout text |
| `han_version/p122signch.pdf`, `p122.txt` | the 2025 version (from G.-N. Han's page) and its text |
| `table_html.txt` | v1 table as transcribed from the arXiv HTML (block assignment) |
| `scripts/parse_table.py` | parse rows and headers from the PDF text (`v1` or `v2025`) |
| `scripts/signs.py` | exact coefficients (python-flint) and sign patterns, `N` and version |
| `scripts/verify_indep.py` | independent exact check by the log-derivative recurrence (plain integers) |
| `scripts/cusps.py`, `scripts/landscape.py` | cusp growth rates Δ(k); survey of open rows (`data/open_v2025.csv`) |
| `scripts/zuckerman.py` | principal parts at cusps and exact-formula terms (mpmath), with self-check |
| `scripts/predict.py` | asymptotic sign prediction per residue (`data/predict_v2025.csv`) |
| `data/jyz_proved.txt` | the 72 Jin–Yao–Zhou cases |
| `data/pattern_provenance.csv` | printed pattern of every row and where it was confirmed |
| `scripts/certify.py`, `batch_certify.py`, `batch_certify_zeros.py`, `selfcheck.py` | earlier Zuckerman-based certificates, w ≤ −1/2 (`data/certify_w_neg.csv`, `certify_w_neg_zeros.csv`); now a cross-check |
| `scripts/holo_identity.py`, `holo_row144.py`, `eis_fit.py` | holomorphic residue classes: exact identities (2 rows), Hecke decomposition + Deligne (`1^4 2^4 3^-2`); Eisenstein fitting (exploratory). Logs in `data/holo_*.log` |
| `scripts/certify_pos.py`, `batch_certify_pos.py`, `validate_pos.py` | weight ≥ 0 certificates (`data/certify_w_pos.csv`) and numerical validation |
| `scripts/exact_crt_all.py` | independent exact sign check of all 447 rows to 10⁴ by multimodular CRT (`data/exact_crt_all_*.log`) |
| `scripts/certify_neg_finite.py`, `batch_certify_neg_finite.py`, `validate_neg.py`, `check_bessel_neg.py`, `exact_check_ext.py` | weight ≤ −1/2 without Zuckerman (`data/certify_w_neg_finite.csv`), numerical validation, Bessel checks, exact checks beyond 10⁴ |
| `scripts/zero_proof.py`, `batch_zero.py`, `zero_cusps.py` | exact proof of zero residues (`data/zero_proofs.csv`); `zero_cusps.py` is the float precursor |
| `proofs/method.md`, `method_pos.md`, `method_neg_finite.md`, `holomorphic_residues.md`, `certified_rows.md`, `zero_residues.md`, `review_findings.md`, `next_steps.md` | proofs, results, review, plan |
| `render/` | rendered table pages (for transcription checks) |
| `proofs/literature.md` | literature check: which rows were already proved elsewhere |
| `writeup/paper.tex`, `paper.pdf`, `supplement.tex`, `supplement.pdf`, `make_tables.py`, `rows_table.tex`, `NOTES.md` | draft paper and its supplement with the row tables (local and in the private repository), the table generator, and the notes on open decisions |
| `repro/` (`run_all.py`, `README.md`, `requirements.txt`, `dump_certificates.py`, `certificates/`) | reproducibility package: reruns every computation of the paper and compares with the recorded outputs; README maps each claim to program and log; last full run `repro/full_run_2026-12-08.txt` (PASS) |
| `scripts/check_signs.py` | exact (fmpz) sign check of all 447 rows to 10⁴; the check the proofs use (`data/check_signs_10000.log`) |
| `scripts/verify_indep_all.py` | recurrence cross-check of all 447 rows to 1000 (`data/verify_indep_1000.log`) |
| `scripts/v1_removed.py` | the 21 rows of the v1 table not in the 2025 table (`data/v1_removed.{csv,log}`) |
| `scripts/discover.py`, `batch_discover.py` | discovery mode (no conjectured period): the 468 rows of both tables (`data/discover_table.{csv,log}`) and the census of 12896 quotients with d ≤ 5, Σ\|e_d\| ≤ 8 (`data/census_S8.{csv,log}`, `census_S8_summary.log`, `census_S8_unlisted_periodic.csv`) |
| `verify_independent/` | independent checker written from the paper alone by a fresh agent (round 8) |
| `review_round8/` | referee review of the round-8 material (dichotomy, discovery mode, census) |
| `data/superseded_2026-12-07/` | the first CRT logs, replaced by clean chunk logs (same per-row results) |
