# Write-up notes (2026-12-08)

**Bottom line.** `paper.tex` / `paper.pdf` is a complete local draft: 42 pages, of which 33 are text and references
and 9 are the appendix tables. It proves:

- all 375 rows of BHHK Table A.1 that Jin–Yao–Zhou (JYZ) left open, so with JYZ all 447 rows hold;
- independent proofs of 69 of the 72 JYZ rows; the other 3 are theorems of BHHK's holomorphic paper.

Three of the 375 were already proved elsewhere, so 372 are new. The paper also settles the 21 rows of the arXiv v1
table that the journal version dropped: 18 are false as printed and 3 are true (Proposition 9.3).

Every computation is stated precisely and can be rerun with `repro/run_all.py`.

**Nothing has been shared, posted, pushed or submitted.** None of it may be without your explicit OK.

Items 1–3 below were decided on 2026-12-08. The TODOs left in the paper are your name and affiliation, other
acknowledgments, and the repository URL and DOI. The journal (item 5) is still open.

## Build
```
python -X utf8 make_tables.py        # regenerates rows_table.tex, jyz_table.tex, v1_table.tex from ../data/*.csv
pdflatex -interaction=nonstopmode --disable-installer paper.tex   # run twice
```
- MiKTeX now has every package the draft needs. You approved the installs; the draft uses amsthm, hyperref, longtable
  and array.
- The last build (2026-12-08) has no errors, no overfull boxes and no undefined references. It leaves 3 mild
  underfull boxes.
- `--disable-installer` stops MiKTeX from trying to install packages during the build.

## Structure
| section | content |
|---|---|
| 1 | Introduction: Theorem 1.1 (all 447 rows), Theorem 1.2 (closed formulas for two rows), method, computer assistance and the status of each claim (§1.4) |
| 2 | Cusp expansions of eta quotients |
| 3 | Finite Farey dissection with explicit error terms, all weights |
| 4 | Bessel bounds |
| 5 | The certificate (Theorem 5.9 `thm:cert`, Computation `comp:cert`) |
| 6 | Identically vanishing residue classes (Computation `comp:zero`, Proposition `prop:zero`) |
| 7 | Three rows of polynomial growth: two identities with Eisenstein series and θ³, and the row `1^4 2^4 3^-2` (Hecke decomposition plus Deligne) |
| 8 | Software; transcription of the table; exact coefficients; proof of Theorem 1.1; Table `tab:comp` listing every computation with its program, output and running time; checks that are not part of any proof |
| 9 | Remarks: the JYZ rows, the arXiv v1 rows (Proposition `prop:v1`, Table `tab:v1`), uniformity, the largest threshold, open questions |
| App. A | Table A (the 375 rows: method, (r,s), n₀, earlier proof) and Table B (the 72 JYZ rows) |

## What you need to decide or check
Decided 2026-12-08: sole author (you), full disclosure of the AI work, code on GitHub plus a Zenodo DOI, journal
later. Items 1–3 below record what that changed; the paper now compiles to 42 pages, still clean.

1. **Authors: decided, sole author (you).** The author line reads "[Sole author: name and affiliation to be added]";
   put in your name and affiliation when you want them. The paper keeps "we", which is usual in single-author papers.
2. **AI disclosure: decided, full disclosure.**
   - §1.4 has a new paragraph, "Use of an AI system". It says the proofs, programs and text were developed with
     substantial help from Claude (Anthropic) through Claude Code, that separate AI reviews checked them, and that
     you directed the project and are responsible for the content. Please read it and change anything that does not
     match how you see your role.
   - An unnumbered Acknowledgments section before the bibliography points to it. Add people or funding there.
   - TODO comments in the source: say so in §1.4 once a human expert has read §§3–5 and §7.3, and match the wording
     to the journal's policy once one is chosen.
3. **Code and data: decided, a public GitHub repository archived on Zenodo.** §1.4 now ends with "[TODO: repository
   URL and Zenodo DOI, once created]".
   - 2026-12-08: at your request, the whole folder is now in a **private** repository,
     `github.com/jiahaozhang2025/eta-quotient-signs` (branch `main`). The local folder is its working copy.
     Making it public, choosing licences (for example MIT for the code and CC BY 4.0 for the data) and connecting
     Zenodo each still need your OK at the time.
   - Left out by `.gitignore` (they stay on this machine only):
     - `source_2409.07164v1.pdf` and `han_version/p122signch.pdf` are the BHHK papers themselves. Redistributing them
       is probably not allowed; the transcribed `data/*.txt` are enough.
     - `render/` holds page images of those PDFs.
4. **Which BHHK version.** The 447-row table comes from the PDF on G.-N. Han's web page, dated 21 May 2025.
   - The paper calls it "Table A.1 of the journal version" and cites IJNT 21 (2025) 2111–2139 with its DOI.
   - That Han's PDF is the published text is an inference, because the publisher's page could not be opened. Please
     check against the IJNT article.
5. **Target journal and length: open (you chose to decide later).** Candidates discussed: the Ramanujan Journal
   (long q-series and eta-quotient papers), IJNT (where BHHK's table appeared; would likely want the 9 pages of
   tables moved to supplementary material), Research in Number Theory (open access, with a fee). Journal policies
   were not checked.
6. **The v1 rows (Proposition 9.3).** Now fully settled (`scripts/v1_removed.py`, `data/v1_removed.{csv,log}`):
   - 18 of the 21 are false as printed. The first counterexamples range from n = 1 to n = 32261.
   - 3 are true and proved: `2^-1 3^-1 4^2` (+0+), `1^-1 3^3 4^-1` and `1^-4 2^10 4^-5` (+++0).
   - The odd one is `1^-1 2^6 3^-2 4^-5 5^-2`. It obeys its v1 pattern up to n = 32260 and fails at 32261. Its signs
     follow ++-- for every n ≥ 73184; that is certified for n ≥ 86169 and checked exactly below.
   - The earlier note said 12 rows were false and 6 unclassified. That was incomplete: the new run (two exact methods
     agreeing) finds violations for all 18.
   - Whether to keep this as a proposition or shorten it to a remark is your call.
7. **JYZ, for you only (not in the paper).** On my reading, several steps in JYZ are only sketched. Examples are the
   positivity claims for the S(−q)/T(−q) series in (7.26)–(7.27), (7.46)–(7.47) and (7.54)–(7.55), which are asserted
   without proof. This has not been checked by an expert; do not repeat it without checking. The paper takes no
   position on it and simply gives independent proofs of 69 + 3 of JYZ's rows.
8. **Bibliography points to confirm at the source.**
   - The theorem numbers in BHHK-holomorphic and in Huang et al. were taken from the arXiv versions.
   - Ono's Theorems 1.64 and 1.65 (Gordon–Hughes–Newman, Ligozat) were confirmed only from papers citing the book.
   - Every title was checked on arXiv or Crossref; details are in `../proofs/literature.md`.
9. **Before any submission:**
   - Rerun the literature search. It was a sample of arXiv up to 2026-12-07; MathSciNet and zbMATH were not
     searched.
   - Have a human expert read §3–5 (the dissection with explicit error terms) and §7.3.

## Reproducibility package (`../repro/`)
- `README.md` maps every statement to its computation, program, recorded output and driver step. It also lists the
  inputs that are not recomputed and the checks that are not part of any proof.
- `requirements.txt` pins the versions: Python 3.13.7, python-flint 0.9.0 (FLINT 3.6.0), mpmath 1.3.0, numpy 2.3.2.
- `run_all.py` copies programs and inputs into `repro/rerun/<timestamp>/`, reruns every step at idle priority, and
  compares the outputs with the recorded ones.
- Tested 2026-12-08:
  - `--quick`: 5 steps PASS.
  - Full run: all 13 steps PASS in about 19 minutes with 4 workers.
  - The summary is in `repro/full_run_2026-12-08.txt`. The work folders are in `repro/rerun/` and can be deleted.
- The running times in Table `tab:comp` come from that full run. Earlier runs on a loaded machine were up to 3× slower.

## Status of this round (2026-12-07/08)
- §§6–7 were rewritten with every hypothesis and constant derived, and checked against the code by hand:
  - the zero classes, with the group, Schreier generators, cusps and valence bound;
  - the Eisenstein and θ³ identities;
  - the Hecke decomposition and thresholds of `1^4 2^4 3^-2`, which were recomputed independently with mpmath.
- §8: each computation has a numbered statement with its program, output and running time.
  - Comp. `comp:exact`(c) is now the all-row recurrence check `scripts/verify_indep_all.py`: 447 rows, n ≤ 1000,
    0 mismatches.
- §9: the v1 rows were classified (item 6 above).
- **Independent referee review (round 7, 2026-12-08).** A fresh agent read the paper and the code without seeing our
  notes or earlier reviews.
  - Verdict: the mathematics is sound; minor revision. No error was found in any lemma, proposition or theorem of §§2–7.
  - It found **one real gap**: the proof of Theorem 1.1 cited the multimodular CRT check for n < n₀. CRT is only rigorous
    if a size bound is known *before* reconstruction, and the code checks it only after. The fix makes the exact
    `fmpz` computation the proof step. It is the new `scripts/check_signs.py`, which checks all 447 rows to 10⁴ with
    0 violations (`data/check_signs_10000.log`). CRT and the recurrence are now labelled cross-checks. The signs are
    the same, so no result changed.
  - It also found two wrong counts (29 → 28 and 79 → 78, because `1^4 2^2 4^-2` is a BHHK-holomorphic row) and
    several minor points:
    - statement scope;
    - Ligozat for weight 3/2;
    - bibliography notes;
    - an irregular CRT log, now replaced by clean chunk logs, with the old ones in `data/superseded_2026-12-07/`;
    - one threshold stated two ways;
    - notation;
    - a missing hypothesis check in §6.
  - All are fixed. Details are in `../proofs/review_findings.md` (Review 7).

## Earlier rounds (kept for the record)

### Accuracy check of the first draft (2026-12-07)
An independent agent checked every number, formula and claim of the first draft against `proofs/`, `data/` and the
scripts. Across all 375 rows of the appendix table it found 0 mismatches.

It found 6 errors, 3 overclaims and about 12 imprecisions. None of them touched the proofs, and all were fixed:
- the v1 remark;
- the growth rates in the remark on the largest threshold (an extra factor 4π);
- the count of earlier proofs among JYZ's rows (10, not 7);
- the bound in Prop 6.1 (384 for a JYZ row; 60 over the 375 rows);
- the median n₀;
- the running time of the w < 0 run;
- the scope of the CRT check, which has since been run on all 447 rows;
- the scope of the parameter reruns (w < 0 only);
- the error magnitudes;
- the descriptions of JYZ's and Kane–Sharma's methods, which were removed as unverified;
- several imprecisions in §§3–5 and §7.

### Notation
- N = n + α throughout §§2–6. In §7.2–7.3, D = 4n+1 (the exponent of g = G(4τ)). In §7.3, D = 3^ν D′
  (ν = the 3-adic valuation of D; the global ν = 1 − w does not occur there), with coefficients b(D) and roots β₁, β₂.
- In §7.1, ω = χ₋₃ (η is only the eta function).
- r, s are both the dissection parameters and (r) a residue class. Renaming them would break the match with the
  scripts and CSVs.
- M is the refinement modulus in §5 and the level in §6.
- λ is the rate ratio in §5 and the Hecke eigenvalue in §7.3.
- A, B are the Schläfli parameters in §3 and the Eisenstein characters in §7.
