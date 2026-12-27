# arXiv submission: what to upload and what to type into the form

Not in use for now: the paper goes to HAL (see `NOTES.md`, "Release plan"). This file is kept for an arXiv
submission if an endorsement comes later.

Build the package first (from `writeup/`, after `paper.pdf` and `supplement.pdf` are current):

```
python -X utf8 make_arxiv.py
```

It writes `arxiv_submission.tar.gz` and test-builds it in `arxiv_test/` (40 pages, no errors on 2026-12-09).

## Files

Upload `writeup/arxiv_submission.tar.gz`. It contains:
- `paper.tex`, `sec/*.tex` and `v1_table.tex`, with every comment and the draft date removed;
- `anc/supplement.pdf`. arXiv lists files in `anc/` as ancillary files on the abstract page and does not compile
  them.

arXiv should detect `paper.tex` as the main file. Check the PDF that arXiv builds before you confirm. It should
match `arxiv_test/paper.pdf`.

## Form fields

| Field | Value |
|---|---|
| Licence | CC BY 4.0 (Creative Commons Attribution 4.0), the same as the repository |
| Archive / primary category | Mathematics, math.NT (Number Theory) |
| Cross-lists | none needed |
| Title | `Effective sign criteria for eta quotients and the conjectures of Bringmann, Han, Heim and Kane` |
| Authors | `Jiahao Zhang` |
| Comments | `40 pages with an 11-page ancillary file of tables. Programs and data at https://github.com/jiahaozhang2025/eta-quotient-signs` |
| MSC class | `11F20 (Primary) 11F30, 11P55, 11P82, 11Y35 (Secondary)` |
| ACM class, Journal reference, DOI, Report number | leave empty |

## Abstract

Paste the text between the lines. It is the paper's abstract with LaTeX line breaks removed. arXiv shows `$...$`
as mathematics. A line that starts with spaces starts a new paragraph.

The abstract contains 1879 characters including paragraph breaks and indentation.

---
Bringmann, Han, Heim and Kane listed 447 eta quotients $\prod_{d\le 5}(q^d;q^d)_\infty^{e_d}$ whose Fourier coefficients appear to have purely periodic signs (Table A.1 of their paper in the International Journal of Number Theory). Jin, Yao and Zhou proved 72 of these patterns, and three more follow from earlier theorems. We prove the remaining 372, give new proofs of those three, and give independent proofs of 69 of the 72.
  The main tool is a sign criterion, with an explicit threshold, for the coefficients of an arbitrary eta quotient on a residue class. It rests on a finite Farey dissection with explicit error terms in every weight. The dominant term on each class is selected by exact arithmetic in cyclotomic fields, which also detects cancellation among the fastest-growing terms, and all inequalities are certified in ball arithmetic. Classes on which the coefficients vanish identically are handled by a valence bound. Three of the rows not proved by Jin, Yao and Zhou have classes of polynomial growth. We settle them by identities with Eisenstein series and with $\theta^3$, and by a Hecke decomposition with Deligne's bound.
  Cancellation of all terms above a given rate yields a corresponding exponential saving. Subexponential growth on a class implies polynomial growth and can be detected from the principal parts at the cusps. Given only the exponents, the criterion gives an eventual pattern and a threshold if its finite searches succeed and every class it reaches has a dominant term or vanishes identically.
  Of the 468 patterns in arXiv:2409.07164v1, 36 fail. The revision corrects 18 and omits the other 18 along with three valid cases. We determine the eventual patterns of all 21 omitted quotients. In a census of 12896 quotients with $d\le5$, $1\le\sum_d|e_d|\le8$ and $\gcd\{d:e_d\ne0\}=1$, the criterion proves the eventual pattern of 10295.
---

## Before you submit

- You submit from your own arXiv account; I do not log in to arXiv or submit for you.
- A first submission to math.NT may need an endorsement. If the form asks for one, it shows a code to send to an
  endorser.
- arXiv makes the source public. The package has no comments. It does include your e-mail address, which is in the
  author line on purpose.
- Optional, but recommended: read the paper yourself first, and add a sentence on what you checked (the comment in
  §1.5 of `sec/s1_intro.tex` marks the place); then rerun `make_arxiv.py`.
