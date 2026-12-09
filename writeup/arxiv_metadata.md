# arXiv submission: what to upload and what to type into the form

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
| Comments | `40 pages; the tables of all rows (11 pages) are an ancillary file. Programs and data: https://github.com/jiahaozhang2025/eta-quotient-signs, doi:10.5281/zenodo.25024136` |
| MSC class | `11F20 (Primary) 11F30, 11P55, 11P82, 11Y35 (Secondary)` |
| ACM class, Journal reference, DOI, Report number | leave empty |

The repository link and the DOI in Comments work only once the repository and the Zenodo record are public. The plan
is to make them public when the paper is announced (`NOTES.md`, "Release plan", step 5).

## Abstract

Paste the text between the lines. It is the paper's abstract with LaTeX line breaks removed. arXiv shows `$...$`
as mathematics. A line that starts with spaces starts a new paragraph.

The text is 1912 characters, and arXiv allows 1920. If the form says it is too long, delete the two spaces at the
start of paragraphs 2 and 3 and join everything into one paragraph. That gives 1908 characters.

---
Bringmann, Han, Heim and Kane listed 447 eta quotients $\prod_{d\le 5}(q^d;q^d)_\infty^{e_d}$ whose Fourier coefficients appear to have purely periodic signs (Table A.1 of their paper in the International Journal of Number Theory). Jin, Yao and Zhou proved 72 of these patterns, and three more follow from earlier theorems. We prove the remaining 372, give new proofs of those three, and give independent proofs of 69 of the 72.
  The main tool is a sign criterion, with an explicit threshold, for the coefficients of an arbitrary eta quotient on a residue class. It rests on a finite Farey dissection with explicit error terms in every weight. The dominant term on each class is selected by exact arithmetic in cyclotomic fields, which also detects cancellation among the fastest-growing terms, and all inequalities are certified in ball arithmetic. Classes on which the coefficients vanish identically are handled by a valence bound. Three of the rows not proved by Jin, Yao and Zhou have classes of polynomial growth; we settle them by identities with Eisenstein series and with $\theta^3$, and by a Hecke decomposition with Deligne's bound.
  On a class where all terms above a given rate cancel, the coefficients are smaller by a corresponding exponential factor, and if they are subexponential they grow at most polynomially, which the principal parts at the cusps decide. Run without a conjectured period, the criterion finds the eventual sign pattern of an eta quotient from its exponents alone, with a proved threshold, whenever every residue class it reaches has a dominant term or vanishes identically and its finite searches succeed. We use this to determine the eventual patterns of the 18 rows that are false as listed in the arXiv version of the table, and in a census of the 12896 quotients with $d\le5$, $\sum_d|e_d|\le8$ and $\gcd\{d:e_d\ne0\}=1$, where it proves the eventual pattern of 10295.
---

## Before you submit

- You submit from your own arXiv account; I do not log in to arXiv or submit for you.
- A first submission to math.NT may need an endorsement. If the form asks for one, it shows a code to send to an
  endorser.
- arXiv makes the source public. The package has no comments. It does include your e-mail address, which is in the
  author line on purpose.
- Optional, but recommended: read the paper yourself first, and add a sentence on what you checked (the comment in
  §1.5 of `sec/s1_intro.tex` marks the place); then rerun `make_arxiv.py`.
