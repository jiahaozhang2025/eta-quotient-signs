# Publication plan for the eta-quotient paper (2026-12-07)

**Your decisions (2026-12-07):**
- proceed with the whole plan, including the full reruns;
- **install** the missing LaTeX packages through MiKTeX;
- **state a general theorem**: the method as a criterion for any eta quotient, with the table as its application.

## Bottom line
- Reading the notes, scripts and the draft turned up **no gap in any proof so far**. I re-derived the inequality
  chains of §3–5 and the structure of §6 and §7.3 against the code.
- What blocks publication:
  1. the proofs in §5–§7 are too compressed for a referee;
  2. there is no runnable package or certificate files;
  3. the comparison with Jin–Yao–Zhou and with earlier circle-method work is missing;
  4. six removed v1 rows are unclassified;
  5. the theorem numbers have been checked only in the arXiv versions.
- The external review you forwarded asks for the same things, plus two more:
  - a comparison with general circle-method results for eta quotients (Chern; Sussman; Banerjee–Bringmann–Heim–Kane);
  - optionally, a more general framing of the method.
- **I need your OK on three things before I start** (questions at the end):
  - about 30 minutes of full reruns for the package;
  - whether to install LaTeX packages;
  - how far to take the "general theorem" framing.
- Everything else is writing and checking. All of it stays local; nothing will be shared, pushed or uploaded.

## What I checked while reading (for calibration)
- **Re-derived by hand against the code; no gap found:**
  - Theorem 3.1: the arc substitution and its orientation, both ray bounds (w ≥ 0 and w < 0), the bound
    Re(1/z) ≥ kξ, the majorant for B(g), and the J_w bounds;
  - Lemma 4.1 (U) and (L), and the cases w = 1/2 and w = 1;
  - the K-term bounds at negative half-integral weight;
  - the normalization of every error term in `certify_pos.py` and `certify_neg_finite.py`;
  - the threshold search: one ok(N₀) is enough by monotonicity, so the search does not have to be minimal.
- **§6:**
  - the conjugation γ_j ∈ Γ₀(L);
  - the fact that χ_j is a character;
  - the vertical-line test for holomorphy at a cusp;
  - the norm-down valence bound wκ/12.
- **§7.3:**
  - the multiplicity-one argument (Sturm at levels 144 and 864);
  - the completeness of the four Eisenstein systems (24 Eisenstein series);
  - the formulas λ_j(D′) = D′²B(D′)T₂(D′) and W(v), and the signs + − −;
  - T₂ ≥ 9/π² and d(D′) ≤ 1.23·D′^{1/3}.

  The 3-power analysis is sound. Two points must be written out in full:
  - why "fits the data and is admissible" gives a valid bound;
  - that Li's theorem gives |a_f(3)| ∈ {0, √3}. The script uses only |a_f(3)| ≤ 3, which is weaker and safe.
- **Still to check while writing:** the six holomorphic-class certificates; the 23 combination-cancellation
  subclasses; the case u₂ = 0 in the §7.3 fit; and every constant I put into the paper. I will check each against
  the script or log it comes from.

## Response to the forwarded review
| review point | action |
|---|---|
| Certificates missing; repository is a placeholder | A local reproducibility package (item 3): one driver, pinned versions, and certificate files per row and subclass (main group, Λ, error terms, N₀). It stays local; the repository URL stays your decision. |
| §7.1 combination not displayed; §7.3 data and constants missing | §7.1: display the two Eisenstein combinations (16 and 8 terms, from `holo_identity.EIS2`). §7.3: a table of the 10 eigencomponents (T₅, T₇, u(0..2), 3-power case, bound) and the full chain of constants up to n₀ = 29. |
| Literature review inadequate; JYZ not read | Read JYZ in full and write the comparison. Compare the analytic machinery with Chern (2019), Sussman, Banerjee–Bringmann–Heim–Kane (arXiv:2610.41569) and BHHK §5, from the papers themselves. Each is cited only after I have read it; nothing is cited from the review's description. |
| v1 table discrepancy | Classify the six rows (item 4b). |
| "Turn it into a general theorem" | Low-cost version (recommended): state the method as a theorem for **any** eta quotient and residue class. If the dominant surviving group has Λ ≠ 0, then sgn a(n) = sgn Λ for N ≥ N₀, with N₀ explicit; this also gives an eventual-periodicity criterion. That is a rephrasing of what is already proved. The research directions (predicting the period, infinite families, termination of the refinement) go into the concluding remarks as open questions; I would not attempt them in this pass. |
| Journal fit | Recorded in `NOTES.md` as input for your decision; no action. |
| "Formalized in Lean" (BBHK) | I will check it in the paper before mentioning it. |

## Work items

### 1. Complete proofs in `paper.tex` (main effort)
Every lemma states its hypotheses, every constant is derived, and every claim is labelled *proved*, *computer-checked*
(with script and log) or *conjectural/heuristic*. If I find a gap, I report it rather than paper over it.
- **§2:** Proposition 2.1 with a proof: the transformation of each factor, convergence for Re z > 0, and why the
  principal terms depend only on gcd(k, L).
- **§3:**
  - Theorem 3.1 split into lemmas: arc geometry; Hankel completion (the deformation justified); ray bounds
    (w ≥ 0 and w < 0); non-principal bound; the B(g) majorant with its explicit tail.
  - The J_w bounds and the sums over k derived one by one (the w = 1 log bound, w = 2 harmonic, ζ for w > 2).
- **§4:** unchanged in content; add the explicit p_m and the monotonicity proofs.
- **§5:**
  - the refinement as an algorithm, with a coverage lemma (the leaves partition the class) and a soundness lemma
    (every faster group vanishes, and k_req);
  - the tail bounds (a) and (b) for k ≤ K₀ and for K₀ < k ≤ Q, as explicit inequalities;
  - Φ(x) written out term by term, with all coefficients;
  - a lemma that one N₀ with Φ(x(N₀)) < ℓ(x(N₀)) proves the sign for all N ≥ N₀;
  - exactly what the program computes, what it asserts, and in which file the result is.
- **§6:**
  - full proofs of: modularity of G_r; the multiplier formula; χ_j is a character; Schreier generators;
  - the cusp principal-part test (with the vertical-line lemma and the linear independence of exponentials);
  - the norm-down valence step, including why each coset's order is ≥ 0;
  - the coefficient bound, with the data per row in a short table or the log.
- **§7:**
  - §7.1–7.2: display the identities and the multiplier/holomorphy and Sturm-type checks.
  - §7.3 in full: the Hecke-stable span; Sturm at levels 144 and 864; the anemic multiplicity-one argument; the
    Eisenstein classification and the derivation of W(v); the Atkin–Lehner–Li structure of each cusp component;
    the recurrence and geometric cases; Li's theorem at 3; the admissibility filter; the constants 9/π² and 1.23;
    and the final inequality D ≥ 114, i.e. n ≥ 29.
- A "computer steps" table listing each claim, the script, the log and the runtime.

### 2. Reproducibility package (local only)
- New folder `repro/` containing:
  - `README.md`: maps each claim of the paper to its script, output and log;
  - `requirements.txt`, pinned: Python 3.13.7, python-flint 0.9.0 (FLINT 3.6.0), mpmath 1.3.0, numpy 2.3.2;
  - `run_all.py`;
  - `certificates/`: machine-readable per-row data.
- `run_all.py` copies `scripts/` and the input data into a scratch work folder, so the reference outputs in `data/`
  are never overwritten. It then reruns everything and compares each output with the logged reference:
  1. exact coefficients and patterns (FLINT; CRT; recurrence);
  2. zero classes;
  3. w ≥ 0 and w < 0 certificates;
  4. the §7 identities and the Hecke argument;
  5. regeneration of the appendix table.
  It prints PASS/FAIL per step. A `--quick` mode runs a sample in about 2 minutes.
- The reviewed proof scripts stay unchanged, apart from bug fixes, which I would report. Certificate dumps come from a
  separate script that calls the same classes.
- **Full run: about 25–35 minutes** (measured parts: negative weight 253 s, positive 50 s, zeros 110 s, holomorphic
  rows about 1 min, CRT about 10 min, coefficients a few minutes). Needs your OK.

### 3. Literature and references
- **JYZ (arXiv:2609.35893):** read in full; write §9 on their method and which rows they cover, and check their
  72 rows against our list.
- **Prior circle-method work for eta quotients:** Chern (J. Number Theory, 2019), Sussman (Rademacher series for
  η-quotients), Zuckerman, BHHK §3/§5, and Banerjee–Bringmann–Heim–Kane (2026). A short, precise statement of what
  is new here: finite dissection with explicit constants in every weight; exact cyclotomic resolution of ties and
  cancellations; small thresholds. Only claims I have checked in the sources.
- **Fresh search:**
  - the arXiv math.NT and math.CO listings for Oct–Dec 2026 (titles and abstracts scanned);
  - zbMATH via api.zbmath.org (citations of BHHK, keyword searches);
  - Crossref for the citing works.

  Recorded in `proofs/literature.md` with dates and queries.
- **Journal versions via your Chrome, read-only:**
  - theorem numbers in BHHK-holomorphic (Abh. Math. Semin. Univ. Hambg.) and Huang et al. (Ann. Comb.);
  - whether the IJNT article has the 447-row table;
  - Ono's Theorems 1.64/1.65, if the book is accessible.

  No downloads without asking; I read the pages in the browser. Unresolved items keep a "[verify]" mark.
- I will not invent any reference.

### 4. Remaining TODOs in `paper.tex`
- a. The JYZ comparison (from 3).
- b. **The six removed v1 rows:**
  - rebuild the v1 row-to-header assignment from `table_html.txt` and the PDF (8 rows are missing from the HTML);
  - compute exact signs to n = 20000 or more;
  - classify each row as one of: true as printed (and proved, if `certify_*` and `zero_proof` succeed);
    fails at an explicit n; or ambiguous header.

  This takes seconds of compute.
- c. Theorem numbers in the journal versions (from 3).
- d. Everything that needs your decision stays a marked TODO: author line, AI/computer-assistance disclosure,
  repository URL, acknowledgements.

### 5. LaTeX
- No installs without your OK.
- I will make the preamble use amsthm/hyperref when present and fall back otherwise (`\IfFileExists`), so the source
  is journal-ready without changing this machine.
- Compile with `pdflatex -interaction=nonstopmode --disable-installer paper.tex`, twice. Edit only with the Write and
  Edit tools.

### 6. Final referee review
- A fresh subagent gets `paper.tex`/`paper.pdf`, `scripts/`, `data/` and `repro/`, but not my conclusions or
  earlier reviews. It is asked to referee: the proofs line by line, the computer claims against the code, and the
  literature claims.
- I fix what it finds and record both in `proofs/review_findings.md`. Then a final compile, and an update of
  `writeup/NOTES.md` with exactly what remains for you.

## Order of work
1. Literature: JYZ, the circle-method papers, the journal checks. This comes first because it can change §1 and §9.
2. §5–§7 proofs, then §2–§4.
3. v1 rows.
4. The `repro/` package and certificates, then the full run (after your OK).
5. Compile, then the referee review and fixes, then `NOTES.md`.

## What stays with you (will be listed in NOTES.md)
- authors and affiliation;
- the AI/computer-assistance disclosure;
- the repository location and licence;
- the target journal (the forwarded review suggests IJNT, Ramanujan J., J. Number Theory, Experimental Math.,
  Math. Comp.);
- whether to install LaTeX packages;
- whether to present the three true v1 rows as an extra result;
- whether to pursue the research extensions in a later paper;
- before submission: a human expert read of §3–5 and §7.
