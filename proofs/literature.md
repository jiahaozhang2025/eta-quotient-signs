# Literature check (2026-12-07)

**Bottom line.** Three of the 375 rows of BHHK's table that Jin–Yao–Zhou do not prove were already proved in earlier
papers. So **372 rows are new**, and our proofs of the other three are independent second proofs.

- A full scan of the arXiv listings for Oct–Dec 2026 (math.NT and math.CO) found no paper after 27 Sep 2026 that proves
  or disproves a further row. The December listings are partial: up to arXiv:2612.07956.
- The same goes for keyword searches of the arXiv API (2025–2026), zbMATH Open, Crossref and the web.
- The published IJNT table is the 447-row table we use, and the theorem numbers we cite in the two Springer papers agree
  with the published versions. Details below.

## 1. Earlier proofs of rows we had counted as open
Each was checked against the paper's own text (read 2026-12-07) and against `data/predict_v2025.csv`.

| row | pattern | earlier proof | how we prove it |
|---|---|---|---|
| `1^4 2^4 3^-2` | `+--` | Bringmann–Han–Heim–Kane, *Sign changes of Fourier coefficients for holomorphic eta-quotients*, **Theorem 1.3** (same number in arXiv:2410.11318v1 and in the published version, Abh. Math. Semin. Univ. Hambg. 2026; stated for n ≥ 1, and C(0) = 1 > 0) | Hecke decomposition + Deligne (`holomorphic_residues.md` §3) |
| `1^2 5^-3` | `+--++` | Z. Huang, T. Huber, J. McLaughlin, P. Wang, Y. Xu, D. Ye, *Sign patterns of certain infinite products*, arXiv:2507.16644v1, **Theorem 1.2(7)**; their Remark 2 names it as a case of BHHK's table | finite Farey dissection, weight −1/2 |
| `1^9 3^-9` | `+-+--+0-+` | same paper, **Theorem 1.2(8)** (Remark 2) | finite Farey dissection, weight 0, zero residue by `zero_proof.py` |

The same paper (Theorem 1.1, Corollary 1.1, Theorem 1.2(1)–(5)) also proves `2^1 5^-1`, `1^-1 2^2 5^-1`,
`1^2 2^-1 4^-1`, `1^3 3^-2`, `1^2 2^-1 3^-2` and `1^4 2^-2 4^-1`. All six are among the 72 rows of Jin–Yao–Zhou.
Its Theorem 1.2(6) and (9) concern quotients that are not in the table.

BHHK's holomorphic paper also proves `1^3 2^-2 3^3` (Thm 1.2), `1^4 2^2 4^-2` (Thm 1.4(1)) and `1^4 2^4 4^-3`
(Thm 1.4(2)). All three are among Jin–Yao–Zhou's 72. Its Thm 1.1 (`1^-2 2^3 4^2`) is not a table row.

## 2. Journal versions (read 2026-12-07 in the user's Chrome, read-only; nothing downloaded)
- **BHHK, IJNT 21 (2025), no. 9, 2111–2139**, doi:10.1142/S1793042125501027. Free access on worldscientific.com.
  - Theorems in the published version: Thm 1.1 (`1^1 5^-2`), Cor 1.2, Thm 1.3 (`1^1 2^2 4^-3`), **Thm 1.4**
    (`1^9 3^-5`). arXiv:2409.07164v1 numbers the last one Thm 1.5.
  - The conjectures are in "Appendix A. Further computational evidence for purely periodic sign changes", **Table A.1**
    ("The list of conjectures"), "verified … up to order q^200000", "the list is not exhaustive".
  - The table is a single image (1112×8194 px). I paged through all of it. It has the same 123 (period, pattern)
    headers in the same order as `data/headers_pdf_v2025.txt`, with the same number of quotients under each header
    as `data/pattern_provenance.csv` (447 in all). I compared every header and every count, and read the entries of
    the first dozen groups one by one; I did not transcribe all 447 quotients.
  - Conclusion: the published Table A.1 is the 447-row table (the 21 May 2025 PDF on Han's page). The paper should
    call it "Table A.1 of [BHHK]".
  - Layout quirk, also present in the image: the header `4/+++-` is printed inside the cell of `3/+--` (no rule between
    them). That is the kind of row-to-header slip that makes the v1 assignment delicate.
  - Their Sec. 5 (finite Farey dissection, weight 2): analytic for n ≥ 1173 when 3 | n, computer below.
- **BHHK holomorphic**, Abh. Math. Semin. Univ. Hambg. (2026), published online 30 Oct 2026, pp. 1–25 of the online
  version, no volume yet, doi:10.1007/s12188-026-00303-4. Open full text on link.springer.com.
  - Theorem numbering in the journal version: Thm 1.1 (`1^-2 2^3 4^2` ≥ 0), Thm 1.2 (`1^3 2^-2 3^3`, period 2),
    Thm 1.3 (`1^4 2^4 3^-2`, period 3), Thm 1.4(1)/(2) (`1^4 2^2 4^-2`, `1^4 2^4 4^-3`, period 8), Thm 1.5, Cor 1.6,
    Thm 1.7. **Same as arXiv; our citations are correct.**
  - It uses [Ono, Thm 1.64] for the modularity of eta quotients, as we do.
- **Huang et al.**, Ann. Comb. 30 (2026), no. 3, 919–943, doi:10.1007/s00026-025-00795-6.
  - Metadata confirmed; the article itself is subscription content ("log in via an institution"). I did not try an
    institutional login.
  - **Theorem numbers checked only in arXiv:2507.16644v1.** The bibliography keeps a note to that effect.
- **Ono, *Web of Modularity***, Thms 1.64 (Gordon–Hughes–Newman) and 1.65 (Ligozat). The book was not opened.
  These numbers are confirmed only by papers that cite the book, now including the published BHHK-holomorphic paper.

## 3. Methodological literature (circle method with explicit errors; signs)
Read on arXiv/ar5iv/journal pages by a literature agent. I re-checked the bibliographic data on arXiv and Crossref
(2026-12-07).
- **S. Chern**, Asymptotics for the Fourier coefficients of eta-quotients, J. Number Theory 199 (2019) 168–191,
  doi:10.1016/j.jnt.2018.11.008, arXiv:1805.08759.
  - Scope: weight ≥ 0, under his hypothesis (1.8). Gives a finite Bessel sum with an O-error whose constant depends on
    the exponents.
  - No sign results; Remark 1.2(3) says an explicit error bound would be needed for signs.
- **E. Sussman**, Rademacher series for η-quotients, arXiv:1710.03415 (unpublished).
  - Scope: negative weight, exact convergent series, no explicit truncation bound.
  - Prop. 3.1 assumes the leading Kloosterman combination does not vanish.
- **A. Barquero-Sanchez, J. P. De Rasis, N. Sirolli, J. C. Villegas-Morales**, On the efficient computation of Fourier
  coefficients of eta-quotients, J. Number Theory 290 (2027) 92–119 (issue dated Jan 2027 per Crossref),
  doi:10.1016/j.jnt.2026.04.007, arXiv:2504.01384.
  - Explicit tail bounds for the convergent series, negative weight only; no signs.
- **B. He, L. Li**, arXiv:2509.10023: explicit circle method for theta-type products to real powers (weight 0), with
  Schlosser–Zhou sign patterns as applications.
- **J. S. Padhi**, arXiv:2609.22324 (16 Sep 2026): explicit Rademacher expansion with exact cyclotomic zero tests and Arb
  ball arithmetic (python-flint 0.9.0 / FLINT 3.6.0).
  - Covers four specific weight-0 products (levels 7, 8, 11, 12).
  - The closest methodological precursor.
- **K. Banerjee, K. Bringmann, B. Heim, B. Kane**, On sign patterns of Fourier coefficients of theta quotients,
  arXiv:2610.41569 (30 Oct 2026).
  - Weight-0 theta quotients; dominant cusps; eventual sign patterns without explicit thresholds.
  - The abstract says the results were formalized in Lean. Per the repository's ASSUMPTIONS.md (agent report, not
    opened by me), the exact formula and five other external results enter as hypotheses.
- **B. Kane, M. Sharma**, arXiv:2606.16213: circle method with explicit constants for the single row `1^1 2^-2 3^-3`
  (weight −2).
  - In the class where the main term cancels, vanishing is proved separately.
- **B. Kim**, Periodicity of signs of Fourier coefficients of eta-quotients, J. Math. Anal. Appl. 385 (2012), no. 2,
  998–1004, doi:10.1016/j.jmaa.2011.07.021 (Crossref checked). Circle method for crank differences; older background.
- **BHHK §3–§5**: Zuckerman's formula (weight ≤ 0) and, for one weight-2 example, a finite Farey dissection.

## 4. Fresh scan, 2026-12-07 (agent; full log was in the session scratchpad)
- **arXiv listings** (fetched with show=2000, so each month's page held all of its entries):
  - math.NT Oct/Nov/Dec 2026: 854/843/158 entries. All titles were read.
  - math.CO Oct/Nov/Dec 2026: 1460/1547/310 entries. About 975 were read; roughly 2300 graph, matroid or polytope
    titles were filtered out by keyword.
  - 28 abstracts were read. Only arXiv:2610.41569 is on target, and it was already known.
  - Near misses, none an f1…f5 quotient: Ma 2610.01156 (finite Borwein products), Li–Cui 2611.02389, Raghava 2610.10578,
    Ai–Mu–Zhu 2610.18377, Prellberg 2610.26878, Merca 2611.22720, Williams 2611.38576 (Kloosterman sums for η^r, no signs).
- **arXiv API** (2025–2026): "eta quotient" AND sign, "sign pattern" (116 hits, all read), "periodic sign",
  "sign changes" AND eta, Bringmann AND Han AND Heim, and variants.
  - Sign-pattern papers outside the f1…f5 shape: He–Li, Padhi, Baruah–Sarma, He–Zhang, Ghoshal–Jana, Ghosh Dastidar
    (×2), Kalita et al., Andrews–El Bachraoui, Dhar–Goswami–Tripathi.
  - Daniels–Huber–McLaughlin–Ye, arXiv:2603.04666, now Res. Number Theory 12 (2026), art. 111,
    doi:10.1007/s40993-026-00794-3 (Crossref checked). Its quotient is Q(q^{bm},q^p)Q(q^{bn},q^p)/(q^p;q^p)^2 with
    p ≡ 1 (mod 4). For p = 5, b = 1 this is `1^2 2^-1 5^-2 10^1` (my computation), which involves f10, so it is not a
    table row.
- **zbMATH Open API**: BHHK = Zbl 1579.11063. `rf:8073105` (documents whose references contain BHHK) gives exactly one
  hit, Huang et al. (Ann. Comb. 2026). Title, abstract and author searches found nothing new. The root-page terms form
  was not submitted; the documented search endpoints answered directly.
- **Crossref**: is-referenced-by-count for the BHHK DOI is 2. The deposited reference lists of BHHK-holomorphic (Abh.)
  and Huang et al. (Ann. Comb.) both cite BHHK, which accounts for both; this is an inference, since Crossref does not
  list citers.
- **Web search**: nothing new apart from Kim (2012), listed above.

## 5. Not done / limits
- No MathSciNet search; we have no access from here.
- I did not open the full text of Huang et al. (Ann. Comb.) or Ono's book.
- Only the abstracts of most scan hits were read.
- The scan covers arXiv only up to 2612.07956 (Dec 2026, partial). Journal papers with no arXiv version would be found
  only through zbMATH and Crossref.
