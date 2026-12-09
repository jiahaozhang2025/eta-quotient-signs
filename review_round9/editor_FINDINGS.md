# Round 9, reader C: editor's and copy-editor's read of the whole paper (2026-12-08)

A fresh agent read the whole paper (47 pp) as a journal editor would, without seeing notes or earlier reviews. It
could not write files; this is its report, condensed by the main session (wording shortened, every item kept).
Dispositions are in `../proofs/review_findings.md`, Review 9.

**Bottom line (reader).** Not ready yet, but close; numbers are consistent to a high degree (every count recomputed
from the tables), four real numerical slips. Submit after: renaming the appendix tables (collide with BHHK's "Table
A.1"; their PDF links point to Tables 1 and 2); fixing the slips; moving Prop 10.3 / Comp 10.4 / Table 6 out of
"Remarks"; defining N, k, rate, main group before the intro uses them; shortening and repairing the abstract;
resolving the worst notation clashes; completing the AI-use paragraph; filling placeholders, MSC, keywords, data
availability.

## 1. Repeated numbers
Verified consistent: 447/468/21/18/3; 375 = 372 + 3; 72 = 69 + 3; ten earlier proofs; 441 = 372 + 69; 443; (r,s)
split 429/12/1/1; thresholds 6626, 6454, 1385, 172, 141, 29; 199 (median 292), 173 (median 470), 225; 79 = 50 + 29,
78 = 50 + 28; 3162 classes; 123 headers; 368 + 79; census 12896, 7069, 770/1039/799, 10295, 2312, 276, 13, periods,
1291 = 132 + 1159, 1159 = 1111 + 48, 131 rows in the census; 32260/32261, 73183/73184, 86169/86181, 15059/15060;
0.11%; the rates; all 22 indices κ of Table 1; 576, 1152, 432, 72; 431·29·80 < 10^6; 81 primes; Table 3 sums.
- 1.1 Remark 10.1: "for the 29 of them whose pattern contains a 0" → 28 (1^4 2^2 4^-2 is not certified).
- 1.2 Abstract, §1.2: the census of 12896 needs the gcd condition (13072 without it).
- 1.3 §5.6: "the 173 rows of weight ≥ 0" (Table A has 176; 173 certified) and "the 199 rows of Table A of negative weight".
- 1.4 Remark 10.6: 0.103747 → 0.103749 (√(31/180)/4 = 0.1037492).
- 1.5 Remark 10.5: "429 of the 443 rows": explain 443.
- 1.6 Prop 7.11 states n ≥ 29, proof gives n ≥ 28.
- 1.7 §8.6 "372 pairs (w, μ_min s)" collides with the headline 372.
- 1.8 §1.2 "about 32000 and 73000" (optional: 32 600 and 73 600).
- 1.9 "79" has two meanings (optional).

## 2. Cross-references
All \ref resolve; numbering consistent; no leftover hard-coded numbers.
- 2.1 Appendix tables "Table A", "Table B" collide with BHHK's "Table A.1".
- 2.2 Duplicate hyperref anchors table.1/table.2: links to Tables A, B jump to Tables 1, 2.
- 2.3 Comp 5.10 and §8.2: "Table A and Remark 10.1" → "Tables A and B".
- 2.4 §1.5 "Sections 2–8 contain no conjectural statements; heuristic remarks ... confined to §10" omits §9; §10
  "Remarks" contains Prop 10.3 and Comp 10.4, used by Thm 5.11 and Prop 6.6. Move them out; fix the §1.5 sentence.
- 2.5 Comp 9.1 step 3 "(Proposition 6.7 and the remark after it)": an unnumbered paragraph; make it Remark 6.8.
- 2.6 Thm 1.1: point to the transcribed list (§8.2).
- 2.7 Cor 5.6 never cited; the intro's "In particular ..." is that corollary.

## 3. Notation
- 3.1 Dissection parameters (r,s) vs residue r and signs s_r (same paragraphs); s also Dedekind sum and s(D) in (7.1).
- 3.2 Thresholds: n_0 (row), N_0 (leaf), n_1 (Cor 5.6, 5.8 and discovery mode), n_1 = 400 (truncation, Lemma 3.4, Comp 5.10).
- 3.3 φ: Euler's φ, phases φ_{h,t}(n), Farey offset.
- 3.4 J_t (Lemma 3.4) vs J_w(k) (Thm 3.5).
- 3.5 η: eta function and a real number η > 0.
- 3.6 Proof of Prop 6.6: Δ(dτ) = η(dτ)^24 clashes with Δ(k) and d.
- 3.7 Proof of Prop 6.7(b): m used twice.
- 3.8 D: set 𝒟, D_0, D = 4n+1, D = g_R − H (Lemma 7.1), entry D of (C,D).
- 3.9 ν: 1 − w, Bessel order, 3-adic valuation.
- 3.10 "group": rate groups and congruence subgroups.
- 3.11 Lesser overloads (Θ, T, U, c, x_0, a, μ, M, R, δ, q, h, k as weight, Λ); σ(k/d), d(n) undefined.
- 3.12 Used before definition: N, k, "rate", "main group" in §1.2; "Kloosterman-type sums" (§1.3); μ* in §5.5;
  "node" (Comp 9.1).
- 3.13 "no principal term at any cusp" / "no principal part at any cusp" / "holomorphic at every cusp".
- 3.14 Row factors run together in print; "mod" written several ways; non-positive/nonpositive; theorem-note
  capitalisation.

## 4. Abstract, introduction, AI statement
- 4.1 Abstract ≈ 310 words; broken parallelism ("to determine ... and for a census"); "375" not introduced; dangling
  "which"; double negative. Suggested rewrite of the last third.
- 4.2 §1.3 opening ("either vanish identically, or grow polynomially, or grow like exp") overclaims.
- 4.3 The "Numerical evidence" paragraph uses k, rate before definition; suggested rewrite.
- 4.4 §1.3 parenthetical on 372 of the 375 rows: suggested rewrite.
- 4.5 §1.4: "according to their abstract ... Lean"; "See also Kim [16]." says nothing; "None of these works".
- 4.6 "then the class is a holomorphic modular form" → G_r; "Whether anything lies in between ... we do not know".
- 4.7 No roadmap; §§8–10 and the appendix not described; census detail in §1.2 could be one sentence.
- 4.8 AI paragraph: say what the author checked; say plainly the reviews were AI reviews, not human verification;
  name model, version, period; give the archive folder; journals want a separate declaration. Repository folder names
  review_* appear in the paper.

## 5. Language
- 5.1 Comp 9.1 step 3: sentence without a main verb; rewrite given.
- 5.2 §5.5 opening uses μ* before defining it.
- 5.3 §3.1 "That B(g) is finite, and how it is bounded, is Lemma 3.4."
- 5.4 §8.2 "where it is identical" (to what?).
- 5.5 Comp 8.1(a) "each pattern is among those obeyed there".
- 5.6 Comp 10.4(a) "it runs Theorem 5.11".
- 5.7 Proof of Prop 10.3(c): "the principal terms ... have the signs + and −" → amplitudes of the main groups.
- 5.8 §9.1 gcd sentence.
- 5.9 §1.3 G_r: give the modulus.
- 5.10 Repeated material (the 1^-1 2^6 ... story in six places; thresholds twice; floating point twice; (r,s) counts
  twice; the ten earlier rows three times).
- 5.11 Comp 5.10: how the pair (r,s) per row was chosen.
- 5.12 §9 / Table 5: say that no quotient produced "?" or "too fine".

## 6. Bibliography
All 25 entries cited, every citation has an entry.
- 6.1 [5] BHHK: add v1 (the paper relies on the v1 table).
- 6.2 [6] BHHKhol: no volume/pages. 6.3 [4] BDSV: 2027 volume with a 2026 DOI; check.
- 6.4 arXiv-only entries [3], [11], [13], [15], [19], [22]: check publication; versions.
- 6.5 DOI and style inconsistent; DLMF entry style.
- 6.6 Software not cited (FLINT, python-flint, mpmath, numpy); the archive should be an entry.

## 7. Layout
- 7.1 No overfull boxes; three underfull (Comp 5.10 output paragraph; bib entry [5]).
- 7.2 Duplicate anchors (2.2). 7.3 Table 3 caption quotes. 7.4 Table 3 tiny fractions.
- 7.5 Appendix tables: caption width; \tfrac crowding; (r,s) without parentheses; method code "P" vs heading "P";
  columns w, (r,s), "earlier proof" not explained.
- 7.6 Table 1 heading "rows ([13])" → "rows (Table B)". 7.7 Table 4: column "used in" holds computation numbers;
  caption says "used in the proofs" but includes cross-checks and Comp 9.1.
- 7.8 Table 6 caption 9 lines. 7.9 Appendix after references; §9 has a single subsection; "Four lemmas" title.
- 7.10 Missing MSC2020, keywords, data availability, funding/competing interests.

## 8. Length and organisation (journal may ask)
(a) Tables A, B as supplementary files; (b) §8.1, Table 4, §8.6, Rem 7.13 and file names to the README; (c) justify
§7.3 (4 pp re-proving [6, Thm 1.3]); (d) shorten the §9 census paragraphs; (e) move Prop 10.3 / Comp 10.4 / Table 6,
merge Remarks 10.5, 10.6 into §5.6; (f) trim §8.2. The core §§2–5 is appropriate.

## Placeholders
Author line; "Draft of \today"; repository URL and DOI (§1.5); human-expert TODO (§1.5); pdfauthor; acknowledgments
TODO; the draft header comment in paper.tex. Implicit: [6] volume/pages, [4] year, repository bib entry, MSC,
keywords, data availability.

## Not checked by the reader
The mathematics; correctness of computations and data beyond recounting from the tables; transcription of BHHK's
table; descriptions of cited works and bibliographic data against sources; repository contents; the PDF was not
rebuilt from the current sources.
