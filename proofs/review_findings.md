# Independent review of the weight ≤ −1/2 certificates (2026-12-06)

The reviewer was a separate agent, briefed to look for gaps adversarially. It had read access to `method.md`, `certify.py`
and `zuckerman.py` and could run its own scripts, but did not edit project files. This is a condensed record of
its report and of what was done about each point.

## Verdict
No gap found. The 162 open rows and 13 JYZ control rows are valid proofs, **conditional on Zuckerman's exact
formula in the z^{−w} normalization** (method.md §2).

## Findings and resolution

| # | Severity | Finding | Resolution |
|---|---|---|---|
| 1 | minor (presentation) | BHHK Thm 2.2 as printed, with BHHK's own convention F((h+iz)/k) = χ(−iz)^{−κ}F_ρ, appears to give e^{πi/4}p(n) for F = 1/η, i.e. a missing factor i^κ. method.md also wrote "weight −κ"; in BHHK κ is the weight itself. | method.md §2 reworded: the dependency is now stated as Zuckerman's theorem in the z^{−w} normalization (the one confirmed numerically), and the reviewer's i^κ remark is recorded as unverified by me. Notation fixed. |
| 2 | minor (interval rigor) | `certify.py` took `max()` over Arb balls. When balls overlap, Python's max can return a ball whose upper end is below the true maximum, by about 2^−190 relative. | Fixed: Kmax is now the maximum of the exact upper endpoints. |
| 3 | minor/risk (provenance) | The pattern certified for each row was the shortest header pattern its computed signs obey, not the printed row-to-header assignment. | Fixed: `data/pattern_provenance.csv` now records the printed pattern for all 447 rows. 368 rows equal the v1 HTML header assignment. The other 79 (the 18 rows whose v1 header was wrong and the 61 rows past the truncated HTML) were checked by eye on the rendered 2025 PDF, pp. 19–23. All 447 agree. |
| 4 | minor | `batch_certify.py` did not check that the exact data obey the pattern. | Fixed: both batch scripts now assert that the pattern equals the printed one and appears in the `matched` column (exact coefficients, n ≤ 10⁴). |

## What the reviewer checked independently
- **§1 cusp expansions:** compared directly in mpmath for 5 rows, k up to 60, all h, two values of z. Worst
  relative difference was 3e−28.
- **§2:** the circle-method integral was re-derived. Summing k ≤ 120 reproduces exact a(n) at n = 5, 37 and 523 for
  three rows.
- **§3 Bessel bounds (U), (U0), (L):** re-proved, then tested for ν = 1/2…19/2 and y from 1e−4 to 1e3.
- **§4 exact tests:**
  - `sqrt_cyclo` is correct for all squarefree m ≤ 400.
  - exact_w = k^{ν−1}ρ_k for every explicit term.
  - `cyclo_is_zero` agrees with numerics on 300 random cases.
- **§5:** every error term is accounted for, and the constants, the monotonicity and the binary search are right.
- **Subclass logic:** the subclasses cover each residue class completely. Undecidable cases raise errors rather than
  certify.
- **Reruns:**
  - all 175 certificates reproduce n₀;
  - 8 removed v1 rows certified against their wrong v1 patterns all fail with CONFLICT;
  - an independent plain-integer expansion confirms every pattern for n ≤ 1000;
  - `selfcheck.py` on 4 rows finds no violation (worst ratio 0.967).

## Not checked by anyone yet
- Zuckerman's original paper and its hypotheses.
- Whether the 162 rows are really open, i.e. not proved elsewhere besides JYZ.


---

# Review 3: weight ≥ 0 certificates (`method_pos.md`, `certify_pos.py`), 2026-12-06

**Verdict: no gap affecting any of the 216 PROVED weight ≥ 0 certificates (173 open rows).** One latent soundness hole
and three minor items were found; all are fixed. The batch was rerun with no change to any n₀ or verdict
(`data/certify_w_pos_before_review3.csv` vs `data/certify_w_pos.csv`).

| # | finding | resolution |
|---|---|---|
| 1 | **Latent gap.** A faster group that cancels only as a group needs all its arcs in the Farey sum, but N ≥ s·k² was enforced only for the main group. No current w ≥ 0 subclass triggers it. 23 subclasses of w ≤ −1/2 rows would, if those rows were rerun with this method. | `certify_pos.py` now requires N ≥ s·k² for the largest modulus among the main group and the non-termwise-vanishing faster terms; documented in method_pos.md §5. |
| 2 | S_max, B_max took the max of balls with `>` (it could pick the wrong ball if two overlap) | fold upper endpoints |
| 3 | §1 said dφ = dz/(ik); orientation not explained | wording fixed |
| 4 | the batch did not cross-check zero residues against `zero_proofs.csv` | assert added (verdict downgraded if not PROVED) |
| 5 | Note: the bounds are nearly sharp in places (ratio up to 0.99 at n ≈ 1500); the range K₀ < k ≤ Q is never active at the certified n₀ | no change; do not tighten constants |

How the reviewer checked:
- re-derived §1–§5 by hand;
- independent mpmath code with its own Dedekind sums: the cusp expansion matches the product to 1e−26;
- |a − S_Q| ≤ E_P + E_R for 6 rows (w = 0 … 4) at four (r, s) settings;
- on every arc, the principal integral stays within 0.94 of the completion bound;
- a pointwise chain test on about 13,000 points in 9 rows, with K₀ = 60 and 4–10: no violations;
- reproduced n₀ for two rows.

Not checked: the `certify.Row` internals (they were covered by review 1).

# Review 4: holomorphic residue identities (`holomorphic_residues.md`, `holo_identity.py`), 2026-12-06

**Verdict: no GAP, no RISK.** Full report: `review_holo.md`; the reviewer's scripts are in `review_holo/`.

How the reviewer checked:
- Recomputed every multiplier statement with Knopp's Jacobi-symbol formula, with no Dedekind sums.
- Checked the Eisenstein transformations numerically to 1e−46 and the identities as functions near cusps.
- Recounted the cusps independently.
- Recomputed coefficients by a log-derivative recurrence: exact to n = 3000 and modulo two primes to 40000.
- Redid the sign algebra by hand.

The notes are all applied:
- asserts for the Eisenstein hypotheses, the constant-term weighting, a nonzero residue class, and integral α ≥ 0;
- doc wording on the holomorphy of Θ_R and on what D's multiplier is;
- the row-3 n₀ (141 needs `60 1/8 1/2`), with logs saved in `data/certify_pos_holo_rows.log`;
- headline wording;
- the citation of Thm 4.6.2 for weight 2.

Row `1^4 2^4 3^-2` (`holo_row144.py`) was added after this review; it is covered by review 5.

# Review 5: Hecke-decomposition proof of `1^4 2^4 3^-2` (`holo_row144.py`), 2026-12-06

**Verdict: no GAP, no RISK; the PROVED verdict stands.** Full report: `review_row144.md`; the reviewer's scripts are in
`review_row144/`. All notes are applied and the script was rerun: PROVED, `data/holo_row144.log`.

| # | note | resolution |
|---|---|---|
| 1 | The case-A admissibility filter (purely imaginary a, \|a\| ≤ 6) decides the two T₅ = −2 components, but the write-up did not say so | write-up §3 step 7 states both filters, why the true case always survives, and the case-A bound |
| 2 | The threshold was off by one: N ≥ 114 means n ≥ 29, not 28 | fixed in the script (ceiling) and in all documents; harmless, since the exact check runs to 250000 |
| 3 | The W(b) closed form was asserted but not derived | derivation added (§3 step 6); the reviewer confirmed it exactly for b ≤ 200 |
| 4 | Level 864 for the depleted series was not justified | justified in step 4 (144 would suffice) |
| 5 | The classification wording was backwards | the 6 components are cuspidal because T₅ ∉ {±26}; \|T₅\| ≤ 10 is only a consistency check |
| 6 | The script did not check its own hypotheses | asserts added for BCOEF/PMAX vs the Sturm bounds, the GHN conditions and character, and Ligozat; constant term of T_m g made explicit; max of balls via upper endpoints. PMAX = 101 is now rejected |
| 7 | Conservative choices: g is already on Γ₀(72), and Li gives \|a₃\| = √3 | no change |

How the reviewer checked:
- Independent coefficients by an exact recurrence (n ≤ 3000) and a Jacobi/Gauss route (n ≤ 425000): no mismatches,
  and the pattern holds to 425000.
- mpmath check of the modularity of g.
- The Hecke decomposition redone in a different basis.
- g_μ(N) = λ_μ(N′)u_μ(b) verified for odd N ≤ 34693.
- Deligne consistency of the cusp eigenvalues for p ≤ 34693.
- The full inequality checked pointwise for N ≤ 1.7·10⁶: a margin of at least 1.887.
- The constants 9/π² and max d(N′)/N′^{1/3} = 1.2228.

Not checked: the cited theorems themselves, and which newforms the components are (no network or LMFDB access).

# Review 6: weight ≤ −1/2 without Zuckerman (`method_neg_finite.md`, `certify_neg_finite.py`), 2026-12-07

**Verdict: no GAP; every PROVED verdict in `data/certify_w_neg_finite.csv` is justified.** Full report:
`review_neg_finite.md`; the reviewer's scripts are in `review_neg_finite/`. All notes are applied and the batch was
rerun: 199/199 open and 26/26 JYZ rows PROVED. Every n₀ is ≤ 6454. The only change from the previous run is
`1^3 2^2 3^-6 4^-9 5^-5`, whose n₀ went from 15811 to 6454 at the new grid point (1/2, 4). The previous run is kept as
`data/certify_w_neg_finite_before_review6.csv`.

| # | label | note | resolution |
|---|---|---|---|
| 1 | LATENT | The batch's `kreq>kmain` note compared row-wide maxima, so it never fired. 23 subclasses in 6 rows have kreq > k_main. The requirement itself was enforced and never binds (N₀ ≥ 114, s·kreq² ≤ 16) | note computed per subclass; it now reports the 23 subclasses |
| 2 | MINOR | The outlier's CSV verdict still said "needs exact check to n0" | resolved by #4: it is PROVED within 10⁴ |
| 3 | MINOR | method §4 said the exact check stops at 10⁴, without the 32768 extension; README not updated | wording fixed; README updated |
| 4 | MINOR | One uniform C_w from y_min makes the (a) bound loose for large m; s = 4 raises y_min | (1/2, 4) added to the grid; the outlier's n₀ is now 6454 |
| 5 | MINOR | `validate_neg.py` cannot separate I_{w−1} from I_{1−w} | stated in method §5; the order is settled by Lemma A and `check_bessel_neg.py` |
| 6 | MINOR | The sin(νπ) wording | now says that only \|sin νπ\| = 1 is used |

How the reviewer checked:
- Re-derived §1–4 and matched them to the code line by line.
- Independent mpmath recomputation of S′_max (agrees to 1e−45) and C_w (12 digits).
- Quadrature of the ray and arc integrals in 2814 cases: worst ratio 0.92 of the bound.
- Bessel bounds checked in 372 (w, μ_min·s) cases.
- Whole-chain pointwise test at 45,768 points with exact a(n): max ratio 0.985, and the sign is right wherever the
  chain certifies.
- Reruns at 7 parameter sets and K₀ ∈ {30, 60, 100}: all 225 rows certify, and none flips.
- An independent multimodular (CRT) exact sign check of all 225 rows to n = 10001 (the outlier to 32768), and of 11
  rows to 30000.

Not checked by the reviewer: the w-independent parts reviewed in reviews 1 and 3 (Farey dissection, cusp expansion,
B′ majorant, Row internals), apart from spot checks.

## Write-up accuracy check (2026-12-07)
An independent agent checked `writeup/paper.tex` against these notes, the data and the scripts. The full table of
findings and fixes is in `writeup/NOTES.md`. Three findings correct these project notes, not only the draft:
- **README item 1 (v1 rows) was wrong.** Three of the 21 removed v1 rows are true as printed in v1: `2^-1 3^-1 4^2`
  (+0+), `1^-1 3^3 4^-1` (+++0) and `1^-4 2^10 4^-5` (+++0). Each obeys its v1 header for n ≤ 20000 (re-checked by me
  with `signs.EtaCoeffs`). `certify_pos.py` and `zero_proof.py` prove them, with n₀ = 92, 130 and 653.
- **`zero_residues.md` §6:** the largest coefficient bound is 384 (JYZ row `1^-3 2^9 3^1 4^-6`), not 96. Over the
  open rows it is 60. Harmless: the exact data go to 10⁴.
- **Median n₀ for w ≤ −1/2:** 292 over the 199 open rows; the 287 quoted earlier included the 26 JYZ controls.
- **Exact signs for all 447 rows by CRT (2026-12-07).** Review 6's multimodular check (`review_neg_finite/exact_crt.py`)
  covered only the 225 rows of weight ≤ −1/2. `scripts/exact_crt_all.py` ran it on all 447 rows for n ≤ 10⁴:
  0 violations, largest coefficient 190 digits (logs `data/exact_crt_all_*.log`). The first run stopped after
  row 251 when its background shell exited; rows 252–447 were rerun in four chunks.

# Review 7: referee review of the full paper (`writeup/paper.tex`), 2026-12-08

**Setup.** A fresh agent read the paper source, the programs, the data and the logs. It was told not to open
`proofs/`, `writeup/NOTES.md`, `README.md` or the earlier review files, so it saw none of our own conclusions. It
modified nothing, and its only writes were scratch scripts.

**Verdict.** The mathematics is sound; minor revision. It checked every lemma, proposition and theorem in §§2–7 line
by line and found no mathematical error. The code implements what each Computation says, with the stated parameters.
It found one real defect in the proof chain (finding 1) and a dozen minor points. All are fixed.

| # | kind | finding | fix |
|---|---|---|---|
| 1 | GAP | The proof of Thm 1.1 cited Comp. `comp:exact`(b), the multimodular CRT check. CRT gives the true a(n) only if \|a(n)\| < M/2 is known in advance. The code checks \|a(n)\| < M/2^40 only *after* reconstruction, which is evidence, not proof. No simple a-priori bound closes the gap: the saddle-point majorant exceeds M/2 for 10 rows at n = 10⁴. The exact `fmpz` computation (a) is a valid proof and gives the same signs. | New `scripts/check_signs.py`: exact `fmpz_series`/`fmpz_poly` coefficients (routines of `signs.py`) and an explicit check sgn a(n) = s_{n mod P} for all 447 rows, n ≤ 10⁴. Result: 0 violations; largest \|a(n)\| has 190 digits (`data/check_signs_10000.log`, 34 s). Comp. `comp:exact`(a) is now this program. §8.4 cites (a). (b) and (c) are labelled cross-checks, and (b) says why it is not a proof. The driver step `signs` runs `check_signs.py` and is now in `--quick`. Comp. `comp:v1` and `comp:row144` already used exact `fmpz` coefficients (checked). |
| 2 | ERROR | Remark `rem:jyz`: "29 of them whose pattern contains a 0" should be 28. One of the 29 JYZ zero rows, `1^4 2^2 4^-2`, is a BHHK-holomorphic row and is not among the 69 certified. | 28. |
| 3 | ERROR | §8.4 case 1: "(79 rows)" should be 78, for the same reason. | 78. Case 4 now also notes that Prop `prop:zero` proves the zero classes of `1^4 2^2 4^-2` independently. |
| 4 | MINOR | Prop `prop:v1` cites Thm `thm:cert` and Prop `prop:zero` for rows outside Table A.1, but both were stated only for Table A.1 rows. | Both statements (and the proof of `thm:cert`) now include the rows and patterns of Prop `prop:v1` handled by Comp. `comp:v1`, which runs the same programs. |
| 5 | MINOR | "Ligozat's formula [Ono, Thm 1.65]" was applied to θ³ (weight 3/2); Ono states it for integral-weight eta quotients under the hypotheses of Thm 1.64. | Comp. `comp:holo2` step 3 now cites Remark `rem:ligozat`. That remark proves the criterion from Prop `prop:cusp` and Lemma `lem:vertical` in every weight, and says how it relates to Ono's statement. The uses at weight 3 on Γ₀(144) stay as they were. |
| 6 | MINOR | Author notes ("[Theorem numbers … confirmed only from papers citing the book]", "[… cited from the arXiv version]") were printed in the bibliography. | Removed from the paper; kept in `writeup/NOTES.md` item 8 for the user. |
| 7 | MISMATCH | Comp. `comp:exact`(b) said "about 14 minutes", but the recorded logs summed to about 41 minutes. `data/exact_crt_all_1_251.log` was a renamed, truncated full run (no TOTAL line, a hand-added note). | The recorded CRT logs are replaced by the five genuine chunk logs of the full repro run of 2026-12-08 (812 s in all). Every per-row line is identical to the old logs (checked; the driver also compared them). The old logs were moved to `data/superseded_2026-12-07/`, with a README. |
| 8 | MINOR | Threshold for `1^4 2^4 3^-2`: the proof said N ≥ 113, while Comp. `comp:row144` and the remark said N ≥ 114. | The proof now says D > 112.3, i.e. n ≥ 28, in particular n ≥ 29. The computation and the remark say the program's threshold is D ≥ 114 (also n ≥ 29). |
| 9 | MINOR | Lemma `lem:Bmaj`: J_t was a scalar but X^{J_t} was defined through a multi-index. | Written e^{−2πξJ_t}, with J_t ≥ 0 noted. The proof shows ∏ X_d^{j_d} = e^{−2πξJ_j}. |
| 10 | MINOR | Notation clashes: η as χ₋₃; α as a root; μ, ρ_b; N = 4n+1 in §7.3 against N = n+α; b as both coefficient and exponent. | §7.1: χ₋₃ is now ω. §7.3: D = 4n+1 = 3^ν D′ (ν = 3-adic valuation), coefficients b(D), ϱ_ν, roots β₁, β₂, constants C₁, C₂. Comp. `comp:holo1` now says why 864 is used (every level uvt divides it). Kept on purpose: (r, s) as dissection parameters, which match the code; μ as the index of the §7.3 components. |
| 11 | MINOR | Lemma `lem:valence`: κ is the index in SL₂(ℤ) and −I ∉ Γ′, so the bound is twice the usual Sturm bound. | A remark after the lemma says so. |
| 12 | MINOR | The proof of Prop `prop:zero` uses Lemma `lem:vertical` for G_r without checking its expansion hypothesis. | New paragraph in §6.2: with z′ = i/(cτ′+d), Prop `prop:cusp` (valid for complex z with Re z > 0) gives the required absolutely convergent expansion of (cτ′+d)^{−w} G_r(gτ′); the factor e^{2παz/k} cancels against q^α. |
| 13 | NOTE | In case A of Lemma `lem:row144struct`, the data u(1..8) also fit the recurrence; only Deligne's bound excludes it. | A sentence added (checked: a = ∓4√−3 reproduces u(4) = −54/7). |

**Checked after the fixes.**
- The paper compiles twice with no errors, no overfull boxes and no undefined references; it is now 41 pages.
- Driver steps `signs` (with `check_signs`) and `exact_crt` PASS against the new recorded files.
- `repro/run_all.py --quick` (6 steps, now including `check_signs`) PASS on 2026-12-08. The other steps are unchanged
  since the full run of the same day (13/13 PASS, `repro/full_run_2026-12-08.txt`).
- §7.3 rename: the diff was read line by line. The conductors u, v in "uvt" were left untouched; a first attempt that
  used v for the exponent was reverted for that reason.

**Not checked by the referee:** the journal versions of [Ono], [HHMWXY] and [BHHKhol] (theorem numbers); the 2026
arXiv references (no internet use).

# Review 8: independent checker and referee pass on the round-8 material, 2026-12-08

Round 8 added Theorem `thm:dichotomy`, Corollary `cor:lower`, Proposition `prop:subexp`, discovery mode
(Computation `comp:discover`, Proposition `prop:discover`), the census (§9.1) and the new columns of Table `tab:v1`.
Two fresh agents checked it. Neither could write files, so the main session saved their reports unedited:
`verify_independent/FINDINGS.md` and `review_round8/FINDINGS.md`.

## A. Independent checker (`verify_independent/`)

**Setup.** A fresh agent wrote its own programs from the paper alone. It did not read our scripts, data
interpretation, notes or reviews; it used only the input files and the certificate files to be checked.

**Result.** No error in §§2–6 and no error in the certificates.
- **A (exact signs):** all 447 rows to n = 10⁴, no violation. Its implementation uses Euler's recurrence plus
  `fmpz_poly` products and checks the inverse-product identity.
- **B (certificates):** all 3168 leaves of 443 rows recomputed from the definitions:
  - its own refinement reproduces the leaves;
  - (H1)–(H3), k_req, its own S_max, B_max and error triples;
  - (i)–(iv) at the listed N0;
  - n0 equals the listed value in every row;
  - every statistic quoted in the paper reproduced exactly.
- **C (vanishing classes):** all 79 rows with a 0 pass. Its own group search reproduces Table `tab:groups`.

| # | kind | finding | fix |
|---|---|---|---|
| F1 | UNDERSPECIFIED (matters) | End of §4: "μ_min is the least principal μ_t(g)". The certificates use the least μ over principal terms with c_t ≠ 0. Read literally, C_w for `1^7 2^-7 3^-10 4^-2 5^3` would be 980 instead of 1.08, and (iv) would fail at the listed N0. The c_t ≠ 0 reading is the correct one: terms with c_t = 0 vanish identically. Under the literal reading n0 would be 362 instead of 214, still < 10⁴. | §4 now defines μ_min over principal terms with c_t ≠ 0 and says why. |
| F2 | UNDERSPECIFIED | (T2) "each principal pair (μ,c)" does not say per index or per distinct μ, nor whether c = 0 counts. | (T2) now reads "each principal index t at g with c_t ≠ 0 … one pair for each such t". |
| F3 | COSMETIC | The columns of the certificate files are not documented. | New section "The certificate files" in `repro/README.md`. |
| F4 | IMMATERIAL | (H3) "every principal value": does c = 0 count? | No change. The stronger form, with c = 0, holds on every leaf. |
| F5 | IMMATERIAL | Tie-breaking in the group search. | No change. Its search reproduced Table `tab:groups`. |
| F6 | OBSERVATION | Prop `prop:ineq` is nearly sharp in two sanity cases (43 digits); 600 bits decide them. | None needed. These are not proof steps. |

## B. Referee pass (`review_round8/`)

**Setup.** A fresh referee checked only the round-8 material, the proofs and `discover.py`. It reran all 468 table
rows in an instrumented copy. The census subsection was written during the review and was not checked.

**Verdict.** The new mathematics is correct; no error changes a claim. Prop `prop:discover`(a), (b) and Table `tab:v1`
match the data exactly: 11 CSV fields agree on all 468 rows.

| # | kind | finding | fix |
|---|---|---|---|
| 1 | ERROR | `comp:discover` step 2 cited "(r,s) of Table tab:comp", which lists none. | The six pairs are listed in order, noting that the first always succeeded (checked on the table rows and the census). |
| 2 | GAP (no claim changes) | Leaves cut by the modulus cap are not covered by `thm:dichotomy`(b). They occur in 42 rows, 3010 leaves; all lie in classes proved 0 by the test of §6. | §9 opening and step 1 now call them cut leaves. They are decided only by the test of §6, which does not use the theorem. |
| 3 | CODE | `discover.holo_test` did not check the coset count and the Schreier generators. These hold for the 20 groups used on the table rows. | Both checks added; a failure raises an error. The steps `discover` and `census` were rerun with the new code (see below). |
| 4 | OVERCLAIM | "Steps 1 and 2 decide polynomial growth": the check at ∞ (a(n) = 0 for n+α < 0) is missing, and the group search may fail. | The §6 paragraph now includes the check at ∞ and "provided that step 1 finds a group", and states the negative direction. `rem:dichotomy`, the intro and the abstract were softened to match. |
| 5 | OVERCLAIM | "Discovery mode finds the pattern", without qualification (abstract, intro, `rem:open`(2)). Example: `1^5 2^2 3^-3` gives `+-H`. | All three are qualified. |
| 6 | IMPRECISION | `comp:discover`: the outcomes `?`, "too fine" and "error" were not mentioned. | Added: the `?` mark and the leaf cap, and that only "no H, U or ?" counts as resolved. |
| 7 | IMPRECISION | §5.5 opening: "all terms vanish" should be "amplitudes vanish"; "enlarging K0 removes (H3) failures" is not literally true. | Rewritten: only groups of rate > √μ*/(K0+1) are admitted as main groups. |
| 8 | IMPRECISION | `thm:dichotomy`: r, s not introduced; exactness needs ε² ∈ ℚ; the leaf version should not be tied to §5.2. | "Fix dissection parameters r, s"; "if ε² ∈ ℚ". The leaf version is now stated for any class on which each group of rate > ε has amplitude 0 and its non-vanishing terms have k ∣ M, with the proof adjusted. |
| 9 | GAP (trivial) | `cor:lower` needs μ* > 0. | The proof notes that the hypothesis forces it. |
| 10 | IMPRECISION | `prop:subexp`(b) for w < 0: in fact G_r ≡ 0. Also a typo, "N ≥ 1". | (b) now says G_r ≡ 0 for w < 0, by the proof of `lem:valence`: there is no level-one form of negative weight, and v′ is a 24-th root of unity. The w < 0 growth bound was removed. |
| 11 | IMPRECISION | Abstract: "Three rows have residue classes of polynomial growth", but six rows of Table A.1 do. | "Three of the 375 rows …". |
| 12 | IMPRECISION | Caption of `tab:v1`: row 10's 73183 comes from `comp:v1`(b), not from discovery mode; "--" was not defined. | Caption explains both. `make_tables.py` asserts n1 ≤ 86181 for that row. |
| 13 | TYPO | Intro: c used for two things. | The lower bound is now written e^{4πδ√n}, as in `cor:lower`. |
| 14 | CODE REMARK | The merged classes can overlap. Harmless. | Step 3 says so, and why every mark stays a proved statement. |
| 15 | IMPRECISION | `rem:dichotomy`: "grows at most like" (missing N^c); "the table" is ambiguous. | O(N^c e^{4πε√N}); "Table A.1". |

**Not checked by either agent:**
- the census numbers; these are mechanical outputs of `batch_discover.py census 8 --summary`, cross-checked by hand
  against the CSV;
- §7;
- coefficients beyond 30000 for the starred rows of `tab:v1`.

# Review 9: pre-submission read of the whole paper, 2026-12-08

Three fresh readers, each a new instance without access to earlier conclusions:
- A, the mathematics of §§1–6 (`review_round9/mathA_FINDINGS.md`);
- B, §§7–10, the appendix and the census numbers against the data (`review_round9/sectionsB_FINDINGS.md`);
- C, an editor's and copy-editor's read of the whole paper (`review_round9/editor_FINDINGS.md`).

A and B wrote their own scripts and reran parts of the computations independently. The scripts are kept in
`review_round9/readers_scripts/` (copied there on 2026-12-09).

**Verdict.**
- A: no mathematical error in §§2–6. The main chain and (T1)–(T4) are complete; numerical checks agree.
- B: no error in §7; the proof of Theorem 1.1 covers all 447 rows; all appendix rows match the data.
  - One census count was wrong: 197 → 196, from a counting bug on a truncated pattern string.
  - One overclaim, in the abstract.
- C: four numerical slips and many presentation items. None changes a mathematical claim.

## Fixes

| reader # | kind | finding | fix |
|---|---|---|---|
| A1, B3 | OVERCLAIM | Abstract: discovery mode finds the pattern "whenever no residue class is of polynomial growth without vanishing identically" (not proved; caps; 13 U quotients). | Abstract rewritten (C 4.1). Discovery mode now succeeds "whenever every residue class it reaches has a dominant term or vanishes identically and its finite searches succeed"; the intro says the same. |
| B1 | ERROR (data) | "A 0 occurs in 197 of the patterns": the period-200 pattern was stored as `(length 200)`, and the summarizer counted the 0 of "200". | `discover.py` now stores the full pattern. The summarizer counts zeros from the classes column. The one affected row was recomputed with the new code and patched in `census_S8.csv`; all other fields are identical. The summary was regenerated (only this line changed), and line 70 of `census_S8.log` was patched. The text now says 196. |
| B2 | GAP (data) | The proved period-200 pattern of `1^1 2^4 4^-2 5^-1` was not recorded. | Now in `census_S8.csv` (see B1). |
| A2 | INACCURATE | Intro: cancellation "is what makes the pattern periodic"; but the Kloosterman sums depend on n mod k (rows 1, 6, 11 have period 3 with no cancellation). | §1.3 now names both sources. Related work: "which many of the periodic sign patterns require". |
| A3, C 4.2 | OVERCLAIM | §1.3: every class vanishes, or grows polynomially, or grows exponentially. | Restricted to the rows of Table A.1, after refinement into subclasses. |
| A5 | PROBABLY WRONG | §2: "Apostol's z is kz in our notation". | Parenthetical removed. A checked (T) numerically to 1e-30; the book was not consulted. |
| A6 | GAP (small) | `thm:dichotomy` uses `lem:refine`(b) for leaves without a main group. (b) is stated only for leaves with one. | New `lem:refine`(c), with proof; the theorem cites (c). |
| A7 | UNCLEAR | `lem:translates`: "replace γ by −γ" although −γ ∉ Γ′. | Says what is used: −γ ∈ Γ0(M), it acts as γ, and (−γ)_j = −γ_j is integral. s(−d,c) = −s(d,c) moved to (eq:etamult). |
| A8, B8, C 1.2 | INACCURATE | Census of 12896: gcd condition missing (13072 without it). | Added in the abstract and the intro. |
| A11 | UNCLEAR | E_P, E_R never defined, only bounded. | `thm:dissection` defines E = E_P + E_R (rays / non-principal terms) and bounds |E_P|, |E_R|. The uses in §5 now take absolute values. |
| A12, C 3.12, 4.3 | UNCLEAR | `thm:informal` omits k ∣ M and (H3); N, k, rate and main group are used before they are defined. | A paragraph before the theorem defines N, rate, Kloosterman-type sum and group. The theorem now states k ∣ M, the main group and "a mild condition". The numerical-evidence paragraph speaks of groups. |
| A13 | RIGOUR / WORDING | Schläfli: "uniform convergence on H"; (H3) and c_t = 0; "(H3) can be decided too"; `lem:vertical` cited a later branch convention. | Dominated convergence. (H3) needs checking only for c_t ≠ 0, since μ_t ≤ μ_0 and c_0 = 1. (H3) is decidable over ℚ. `lem:vertical` states its own branch. |
| A10 | UNCLEAR | "half-integer" used in two senses. | §4 defines integral and half-integral; the lemma says "w ∈ ½ℤ". |
| A9, C 3.1 | NOTATION | Dissection parameters (r,s) vs residue r and signs s_r. | §3.1 names them "dissection parameters" and states the convention. The other overloads (ν, η, Φ, K) are left: each is local and consistent in use. |
| B4, C 1.1 | COUNT | `rem:jyz` "29 of them". | "28" (already fixed before the readers reported). |
| B5, C 1.4 | TYPO | 0.103747; 0.103189. | 0.103749; 0.103190. |
| B6 | UNCLEAR | M* = 1848 attributed to the wrong quotient. | Split: M* = 1848 for `3^-5 5^3`; it may exceed the cap 720, which bounds a single leaf. M* is named in step 4. |
| B7 | INCOMPLETE / HEURISTIC | Late starts: later exceptions among the 23 quotients with n1 > 30000 were omitted. "numerical data … would suggest a wrong pattern" was vague. "Many … have an elementary explanation" is heuristic, in §9. | Added the three later exceptions. Replaced with checked facts: period 12 on [3000, 6000) for two quotients; for `2^1 3^1 4^-2 5^-2`, no period ≤ 300 on [2000, 5000) and exceptions exactly at n ≡ 19 (mod 20) on [5000, 15059]. Rechecked by the main session with exact coefficients to 16000. "Some of these also have an elementary proof". |
| B9 | INCONSISTENT | Times not from one run of `run_all.py` (812 s, 1033 s, 38 s vs logs). | `tab:comp` now gives the step times of the recorded `run_all.py` runs. §8.1 says so; "812 s" removed. |
| B10 | WORDING | `comp:holo1` "checks … primitive characters": the program does not test primitivity. | The characters are primitive by construction, and the checks are listed as the program does them. |
| B11 | WORDING | `comp:v1`(b): "fails on the classes 5, 7 mod 12" is not logged. | "for which the certificate of (a) fails". The classes are explained after Prop `prop:v1`, from the certified ++-- pattern. |
| B12, C 5.4 | WORDING | §8.2: the transcription argument assumed the printed pattern correct. | Rephrased. The 123 headers give pairwise different sign sequences for n ≤ 10^4 (periods ≤ 15, checked), so a wrong assignment would mean a false printed pattern. |
| B13, C 7.3 | TYPO | Straight quotes in the `tab:row144` caption. | ``…''. |
| B14, C 2.1, 2.2 | LINKS | Appendix "Table A/B" (clash with BHHK's A.1; duplicate anchors). | Fixed earlier this round: the appendix tables are Tables 7, 8; no duplicate destinations. |
| B15 | REPOSITORY | `review_neg_finite/exact_crt.py` and `review_*` files cited. | They are tracked in the repository. No change. |
| C 2.4, 8e | STRUCTURE | Prop `prop:v1`, Comp `comp:v1` and Table `tab:v1` are used by proofs but sat in "Remarks"; §1.5 said §§2–8 have no conjectures. | Moved to new §8.5 "The arXiv version of the table". §1.5 now says §§2–9. |
| C 2.5 | STRUCTURE | Unnumbered converse paragraph after `prop:subexp`. | Now Remark `rem:subexpconv`; `comp:discover` cites it. |
| C 2.6, 2.7 | XREF | Thm 1.1 should point to the transcription; `cor:periodic` was never cited. | Both added. |
| C 1.3, 1.5, 1.7, 2.3 | SLIPS | 173/199 rows; 443; "372 pairs"; "Table A and Remark 10.1". | Fixed earlier this round. |
| C 1.6 | — | Prop 7.11: n ≥ 29 vs the proof's n ≥ 28. | No change: the text already explains that the program's threshold gives 29, and the proof gives 28, in particular 29. |
| C 3.2 | NOTATION | n1 both for thresholds and for the truncation n1 = 400 of `lem:Bmaj`. | The truncation is now m1. |
| C 3.6, 3.7 | NOTATION | Δ(dτ) in the proof of `prop:zero`; m used twice in `prop:subexp`. | η(δτ)^24; coset representatives g_1, …, g_J. |
| C 3.13 | CONSISTENCY | "holomorphic at all cusps" / "no principal part" / "no principal term". | Unified to "no principal term at any cusp" where the meaning is the same. |
| C 4.5–4.8 | INTRO | Weak sentences in related work; no roadmap; the AI paragraph. | Kim's paper is described; "to our knowledge"; BBHK's abstract quoted as such; an "Organisation" paragraph added. AI paragraph: these were AI reviews, not human verification; TODO placeholders for model and versions and for what the author checked; review files named. |
| C 5.1, 5.2, 5.3, 5.5–5.9, 5.11, 5.12 | LANGUAGE | Comp 9.1 step 3 had no main verb; μ* used before its definition; other phrasing. | Rewritten. "node" → "class of the recursion". §5.5 defines μ* first. The (r,s) choice rule is stated in `comp:cert` (from the batch scripts). The census says that no "?" or "too fine" occurred. The gcd sentence was rewritten. |
| C 6.1, 6.6 | BIB | v1 not cited; software not cited; no repository entry. | Entries BHHKv1, FLINT, python-flint, mpmath, numpy and a repository placeholder `repo`, cited in §8.1, §1.5 and the data-availability section. |
| C 7.5–7.7, 7.9 | LAYOUT | Appendix captions and columns; Table 1 heading; Table 4 column; "Four lemmas"; §9 had one subsection. | Captions explain the columns. (r,s) is printed with parentheses as plain fractions. Heading "period" (no clash with method P). Thin spaces in rows. Table 1: "rows (Table 8)". Table 4: column "computation", caption covers the cross-checks. "Lemmas". §9.1 "Discovery mode". |
| C 7.10 | FRONT MATTER | MSC, keywords, data availability, funding. | Added; MSC and keywords marked as suggestions, funding as an author TODO. |

**Left for the author (decisions or information only the author has):**
- the author line, `pdfauthor`, and the repository URL and DOI;
- the AI model names, versions and period, what the author checked personally, and a human expert's reading;
- funding;
- C 8(a)–(f), length and organisation: supplementary tables, moving file names to the README, shortening §9;
- C 5.10, the repeated material;
- C 6.2–6.5, the bibliographic details (BHHKhol volume and pages, BDSV year, arXiv-only entries, DOI style);
- C 1.8, 1.9, 3.3–3.5, 3.8–3.11, 3.14, 7.4, 7.8: optional, or local notation;
- whether to rename the dissection parameters.

**Rebuilt and rerun:**
- `make_tables.py`; the paper compiles (51 pp) with no errors, no overfull boxes, no undefined references and no
  duplicate destinations; all labels and citations resolve.
- `repro/run_all.py --steps discover`: PASS.
- The census step was not rerun after the `discover.py` change. Only the one row with period > 120 changes, and it
  was recomputed with the new code; the summary was regenerated from the CSV.

## Table comparison, discovery and cutoff review (2026-12-23)

- The earlier count of 18 failures covered the 21 omitted quotients. Comparing the printed headers of all
  468 original rows reveals 18 more failures among the 447 retained quotients. All were corrected in the
  revised table. Section 8.5 and `data/v1_patterns.csv` record the comparison.
- The preliminary search in `scripts/discover.py` used divisors of 60. This suffices for the tables and
  census, where all indices divide 60, but missed the principal term for `1^1 7^-1`. The search now uses
  the divisors of the least common multiple of the input indices.
- The estimate for denominators beyond the cutoff uses k ≥ K₀ + 1. Section 5 and the common certificate
  constructor now require K₀ to be a positive integer. The recorded calculations use integer cutoffs.
- The prime checks now use integer square roots. The level-864 calculation checks that the prime range
  covers every prime up to the Sturm bound.

See [the regression checks](../repro/README.md#regression-checks) and [rerun record](../repro/full_run_2026-12-23.txt).
