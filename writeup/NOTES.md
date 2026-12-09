# Write-up notes (2026-12-08)

**Bottom line.** `paper.tex` / `paper.pdf` is a complete local draft of 40 pages, by Jiahao Zhang (sole author, no
affiliation, contact e-mail only). The row tables are in a separate supplementary file, `supplement.tex` /
`supplement.pdf` (11 pages: Tables S1 and S2). After the round-9 pre-submission read (below), what is left before
submission is not mathematics:
- the arXiv submission, by you (see "Release plan" below; the DOI is reserved and the package is built);
- your own check of the paper, and a sentence on it (§1.5; optional, but recommended before posting);
- the journal.

It proves:

- all 375 rows of BHHK Table A.1 that Jin–Yao–Zhou (JYZ) left open, so with JYZ all 447 rows hold;
- independent proofs of 69 of the 72 JYZ rows; the other 3 are theorems of BHHK's holomorphic paper.

Three of the 375 were already proved elsewhere, so 372 are new. The paper also settles the 21 rows of the arXiv v1
table that the journal version dropped: 18 are false as printed and 3 are true (Proposition 8.2).

Round 8 (2026-12-08) added more:
- a dichotomy theorem for classes without a main group, exponential lower bounds, and the subexponential-growth
  proposition;
- discovery mode, which finds the pattern without a conjectured period. It reproduces 441 of the 447 rows, and it gives
  the true eventual patterns of the 18 false v1 rows;
- a census of 12896 quotients with d ≤ 5 and Σ|e_d| ≤ 8 (§9.1).

See "Round 8" and "Round 9" below.

Every computation is stated precisely and can be rerun with `repro/run_all.py`.

**Nothing is public.** The folder is pushed only to your private GitHub repository (item 3). Nothing has been
shared, posted or submitted, and none of it may be without your explicit OK.

Items 1–3 below were decided on 2026-12-08. On 2026-12-09 you also gave the author line (Jiahao Zhang, no
affiliation), confirmed that the AI is Claude and that there is no funding, and asked for the tables to move to a
supplement; all four are done.

Also on 2026-12-09:
- your Harvard e-mail address is the contact address under your name, in the paper and the supplement;
- the AI paragraph and the README say only "the AI system Claude (Anthropic)", with no model name;
- the sentence on what you checked is out for now; a source comment in §1.5 marks the place;
- licences: MIT for the code, CC BY 4.0 for everything else; the repository goes public with its full history.

No visible TODOs are left in the paper. The bibliography entry `repo` has the GitHub URL and the Zenodo DOI. Source
comments remain: what you checked (§1.5), a human expert's reading, and the MSC codes and keywords.

The journal (item 5) is still open.

## Release plan (decided 2026-12-09)

The repository and the Zenodo record are prepared privately; the paper goes to arXiv first; then both go public.

1. **Zenodo DOI, reserved privately: DONE 2026-12-09.** DOI **10.5281/zenodo.25024136**. The draft is
   https://zenodo.org/uploads/25024136, visible only to you, not published.
   - Its contents: resource type Software, the title "Programs and data for ...", author "Zhang, Jiahao" with no
     affiliation, licence CC BY 4.0 (Zenodo's default; add MIT at release), date 2026-12-09 (set it to the release
     date). No files and no description yet.
   - Log-in: "Sign in with GitHub". You authorized the Zenodo app on GitHub account jiahaozhang2025 (scopes
     read:user, user:email, read:org, public_repo) and confirmed with your passkey. You can revoke it in GitHub
     Settings > Applications. The Zenodo profile name shows as "Jahow Zhang"; the record's author is set
     explicitly.
2. **DOI into the files: DONE.** Paper and supplement bibliography, `CITATION.cff`, `README.md`.
3. **arXiv package: DONE 2026-12-09.** `python -X utf8 make_arxiv.py` writes `arxiv_submission.tar.gz`:
   - the paper source with every comment removed and with no date;
   - `anc/supplement.pdf`.
   It also test-builds the package in `arxiv_test/` (40 pages, no errors). Its text matches `paper.pdf` except
   for the date line. Rerun the script after any change to the paper.
4. **Submit to arXiv (you).** Everything to upload and type is in `arxiv_metadata.md`: math.NT, CC BY 4.0, title,
   comments, MSC and the abstract (1912 of 1920 characters).
   - **Status 2026-12-09: blocked, endorsement needed.** In your Chrome, I continued the incomplete submission
     submit/8505201 (it expires 2026-12-23) with your OK:
     - certified your contact details;
     - accepted the Submittal Agreement;
     - set authorship "as an author", the licence CC BY and math.NT.
   - arXiv then refused to continue: the account jiahaozhang2025 is not endorsed for math.
   - arXiv generated an endorsement code for math.NT and e-mailed it to your outlook.com address.
   - The endorser must have submitted 4 papers to math.* between three months and five years ago. On a paper's
     abstract page, "Which of the authors of this article can endorse?" shows who qualifies.
   - Once you are endorsed, the next steps are: upload `arxiv_submission.tar.gz`, check arXiv's PDF, enter the
     metadata, look at the preview, then submit.
5. **After arXiv announces the paper (you say go):**
   - add the arXiv identifier to `README.md` and `CITATION.cff`;
   - make the GitHub repository public;
   - make a GitHub release v1.0 and upload its zip to the Zenodo draft;
   - check the Zenodo metadata (title, author, licence CC BY 4.0 plus MIT, related identifier: the arXiv paper);
   - publish the Zenodo record. **A published Zenodo record is permanent:** its files cannot be changed later;
     only new versions can be added.

## Build
```
python -X utf8 make_tables.py        # regenerates rows_table.tex, jyz_table.tex, v1_table.tex from ../data/*.csv
pdflatex -interaction=nonstopmode --disable-installer paper.tex        # run twice
pdflatex -interaction=nonstopmode --disable-installer supplement.tex   # run twice, after paper.tex
```
- `supplement.tex` takes the paper's theorem and section numbers from `paper.aux` through the `xr` package, with the
  prefix `P-`. So build the paper first. The paper itself refers to "Table S1" and "Table S2" as plain text.
- For arXiv: submit the paper's source as usual and add `supplement.pdf` as an ancillary file (folder `anc/`), or
  as a second document. The paper does not need `supplement.aux`.
- MiKTeX now has every package the draft needs. You approved the installs; the draft uses amsthm, hyperref, longtable
  and array.
- The last build (2026-12-08) has no errors, no overfull boxes and no undefined references. It leaves 3 mild
  underfull boxes.
- `--disable-installer` stops MiKTeX from trying to install packages during the build.

## Structure
| section | content |
|---|---|
| 1 | Introduction: Theorem 1.1 (all 447 rows), Theorem 1.2 (closed formulas for two rows), method, computer assistance and the status of each claim (§1.5) |
| 2 | Cusp expansions of eta quotients |
| 3 | Finite Farey dissection with explicit error terms, all weights |
| 4 | Bessel bounds |
| 5 | The certificate (Theorem 5.9 `thm:cert`, Computation `comp:cert`); classes without a main group (Theorem `thm:dichotomy`, Corollary `cor:lower`, Remark `rem:dichotomy`) |
| 6 | Identically vanishing residue classes (Computation `comp:zero`, Proposition `prop:zero`); classes of subexponential growth (Proposition `prop:subexp`) |
| 7 | Three rows of polynomial growth: two identities with Eisenstein series and θ³, and the row `1^4 2^4 3^-2` (Hecke decomposition plus Deligne) |
| 8 | Software; transcription of the table; exact coefficients; proof of Theorem 1.1; the arXiv v1 rows (§8.5: Proposition 8.2 `prop:v1`, Computation `comp:v1`, Table `tab:v1`); Table `tab:comp` listing every computation with its program, output and running time; checks that are not part of any proof |
| 9 | Discovery mode (§9.1: Computation `comp:discover`, Proposition `prop:discover`) and a census of 12896 quotients (§9.2, Table 6) |
| 10 | Remarks: the JYZ rows, uniformity, the largest threshold, open questions |
| Supplement | Table S1 (the 375 rows: period, pattern, w, method, (r,s), n₀, earlier proof) and Table S2 (the 72 JYZ rows), in `supplement.pdf`; there is no appendix any more |

## What you need to decide or check
Decided 2026-12-08: sole author (you), full disclosure of the AI work, code on GitHub plus a Zenodo DOI, journal
later. Items 1–3 below record what that changed; the paper now compiles to 40 pages plus the 11-page supplement,
still clean.

1. **Authors: decided, sole author (you).** The author line reads "Jiahao Zhang" with no affiliation (your choice,
   2026-12-09). The same goes for `pdfauthor` and the supplement. The paper keeps "we", which is usual in
   single-author papers.
2. **AI disclosure: decided, full disclosure.**
   - §1.5 has a new paragraph, "Use of an AI system". It says the proofs, programs and text were developed with
     substantial help from Claude (Anthropic) through Claude Code, that separate AI reviews checked them, and that
     you directed the project and are responsible for the content. Please read it and change anything that does not
     match how you see your role.
   - It says "the AI system Claude (Anthropic)", without the model (your choice, 2026-12-09). For the record, from the
     session logs: the model was Claude Opus 5.5, through Claude Code, 6–9 December 2026; Claude Haiku 5.5 fetched
     one web page.
   - An unnumbered Acknowledgments section before the bibliography points to it.
   - A "Funding" section says the work received no funding (your answer, 2026-12-09).
   - TODO comments in the source: say so in §1.5 once a human expert has read §§3–5 and §7.3, and match the wording
     to the journal's policy once one is chosen.
3. **Code and data: decided, a public GitHub repository archived on Zenodo.** §1.5 and the data-availability section
   cite the bibliography entry `repo`. It has the GitHub URL and the reserved Zenodo DOI 10.5281/zenodo.25024136.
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
6. **The v1 rows (Proposition 8.2).** Now fully settled (`scripts/v1_removed.py`, `data/v1_removed.{csv,log}`):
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
- Round 8 added the steps `discover` (in `--quick`) and `census`. The full run now takes about 38 minutes.
  - Steps 1–14 PASS with the new driver.
  - `discover` passed again with the final code.
  - `census` gave identical outputs, but the first run reported FAIL. The driver compared a timing column byte for
    byte; that is now fixed, and the step was rerun. See `repro/README.md`.

## Round 9 (2026-12-08): pre-submission read
You answered "Yes, full read". Three fresh readers read the whole paper:
- A, the mathematics of §§1–6;
- B, §§7–10, the appendix and the census numbers against the data;
- C, an editor's and copy-editor's read.

Their reports are in `../review_round9/`. Every finding, with its fix, is in `../proofs/review_findings.md`
("Review 9").

- **Mathematics.** No error found. A rederived the main chain and checked the error terms numerically. B rechecked
  §7, the proof of Theorem 1.1, all 447 appendix rows and the census, partly with its own code.
- **Real errors fixed.**
  - The census count of patterns with a 0 was 197; it is 196. A period-200 pattern had been stored as
    "(length 200)" and its "0" was counted. The full pattern is now stored.
  - Small numerical slips: 28 not 29, 0.103749, 0.103190, the M* attribution, the times.
- **Overclaims fixed.**
  - Abstract: discovery mode needs every class to have a dominant term or vanish, and its searches to succeed.
  - Intro: the source of periodicity, and the trichotomy, which is now restricted to the rows of the table.
  - §9 "late starts": now only checked facts.
- **Small gaps closed.**
  - `lem:refine`(c), for leaves without a main group.
  - The c < 0 case of `lem:translates`.
  - E_P and E_R defined.
  - The Schläfli term-by-term step justified.
- **Structure.**
  - The v1 rows moved from "Remarks" to §8.5, since proofs use them.
  - The converse after `prop:subexp` is now Remark 6.8.
  - Definitions come before the informal theorem; there is an organisation paragraph.
- **Front matter.**
  - The abstract is shorter.
  - MSC and keywords are suggested.
  - New sections: data availability, and funding (TODO).
  - Bibliography entries for the v1 arXiv version, FLINT, python-flint, mpmath, numpy and the repository (TODO).
- **AI paragraph.** It now says plainly that the reviews were AI reviews, not human verification. It has TODO
  placeholders for the model versions and for what you checked.

Not done, left to you:
- the editor's length and organisation options (supplementary tables, trimming §8 and §9);
- the repeated material;
- the bibliographic details to confirm at the source (BHHKhol volume and pages, the BDSV year, the arXiv-only
  entries);
- optional notation renames, including whether to rename the dissection parameters (r,s).

Rerun:
- `repro/run_all.py --steps discover`: PASS.
- The census step was not rerun: only one row changed (the period-200 pattern), and it was recomputed with the new
  code.

## Round 8 (2026-12-08, after the external review)
You asked for all four steps of the proposal:
1. **Small edits.**
   - The intro now features the false v1 row (period 12 to n = 32260, then ++-- from n = 73184 on).
   - New title: "Effective sign criteria for eta quotients and the conjectures of Bringmann, Han, Heim and Kane".
   - Lemma 7.9 already had 3^{1/2}; the reviewer's "|a| = 3" was a pdftotext artifact.
2. **Theory (§5.5, §6.5).**
   - Thm `thm:dichotomy`: a class where every group faster than ε cancels has a(n) = O(N^c e^{4πε√N}).
   - Cor `cor:lower`: exponential lower bounds imply eventual periodicity with an explicit threshold.
   - Prop `prop:subexp`: subexponential growth implies a holomorphic modular form, so polynomial growth for w ≥ 0, and
     the class vanishes identically for w < 0.
   - Rem `rem:dichotomy` states exactly what stays open.
3. **Discovery mode and the census (§9).**
   - Programs: `scripts/discover.py` and `batch_discover.py`.
   - Table rows (Prop `prop:discover`):
     - 441 of the 447 rows get exactly the listed pattern;
     - 4 rows have no principal terms;
     - 2 rows come out as +-H;
     - all 21 v1 rows get their eventual pattern, n1 and last exception. Table `tab:v1` now has these columns.
   - Census of 12896 quotients (1033 s on 8 processes):
     - eventual pattern proved for 10295, including all 7069 of weight ≤ 0;
     - 2312 are holomorphic (no principal terms);
     - 276 have classes of polynomial growth;
     - 13 are unresolved because the group search hit its index cap;
     - 1291 are purely periodic with period ≥ 2. Only 132 of these are in the tables; 1159 are not (list in
       `data/census_S8_unlisted_periodic.csv`). Table A.1 is ordered by pattern and does not claim to be complete, so
       this is not a criticism of BHHK;
     - late starts: 2^1 3^1 4^-2 5^-2 follows +--++ only from n = 15060 on.
4. **Independent checks.**
   - A fresh agent wrote its own checker from the paper alone (`verify_independent/`). It found no error. One
     underspecified definition (μ_min) mattered for one row's listed certificate; it is now fixed in §4.
   - A fresh referee checked the new material (`review_round8/`). It found no error that changes a claim: one wrong
     cross-reference, a code check to add, and overclaims to soften. All are fixed.
   - Details: `../proofs/review_findings.md`, Review 8.

## Status of round 7 (2026-12-07/08)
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
