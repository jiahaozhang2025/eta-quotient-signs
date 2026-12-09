# Referee report, round 8 (2026-12-08)

Written by a fresh referee agent. The agent could not write files, so its final report was saved here by the main
session, unedited apart from this header. Scratch scripts and logs of the agent are in this folder. The fixes are
recorded in `../proofs/review_findings.md` (Review 8).

Times: report at 17:33 local. The paper was being edited during the review. Changed during the review: s1_intro
17:31, s5_certificate 17:31, s8_computations 17:30, s8b_discovery 17:32, paper.tex 17:21, v1_table.tex 17:31,
batch_discover.py 17:29 (re-read in their 17:33 state). Not checked: the census subsection (written during the
review). Unchanged: s6_zero, s9_remarks, discover.py, data/discover_table.csv/.log.

## Bottom line

The new mathematics is correct: no error that changes a claim, in thm:dichotomy, cor:lower, prop:subexp (with its
proof) or the converse paragraph. Every hypothesis of the cited results is met, the constants are justified, and w<0
is handled. prop:discover (a), (b) and Table tab:v1 match the data exactly: an instrumented rerun of all 468 rows in
one process reproduced 11 recorded CSV fields for every row; 441 / 4 / 2 confirmed; all 21 arXiv rows match in
eventual pattern, n1 and last exception.

One wrong reference (comp:discover step 2 cites pairs (r,s) in Table tab:comp, which lists none), one code step that
does less than the text says (discover.py does not check the coset count and Schreier generators; the checks were
verified for every group used on the 468 rows), and several wording points.

## Findings

1. **Wrong cross-reference (error).** s8b comp:discover step 2: Table tab:comp contains no (r,s) pairs. GRID is
   (1/4,1), (1/8,1/2), (1/2,2), (1/8,2), (1/2,1/2), (1/2,4). (1/4,1) succeeded for every leaf of every row (rs column
   "1/4,1" for all 464 rows with principal terms).
2. **Cut leaves are not in case (b) of thm:dichotomy (gap as written; no claim changes).** At a node cut by the
   modulus cap, the current group has terms that do not vanish on the class and whose k do not divide M, so its
   amplitude need not vanish and the bound is not established. Step 3 decides cut leaves by the test of principal
   parts, which does not use the dichotomy. Cut leaves occur in 42 rows (38 of Table A.1, four arXiv rows), 3010 in
   all (e.g. 1^2 2^-1 4^-1: 210 leaves of modulus 420 needing 1260); all lie in classes that step 3 proves 0.
   Fix: say that cut leaves are decided only by step 3.
3. **discover.holo_test skips the checks of comp:zero step 1 (verified harmless).** No check that the number of
   cosets is kappa and that every Schreier generator lies in Gamma'. Verified for all 20 groups used on the 468 rows.
   Fix: add the two assertions. Census groups not checked.
4. **"Steps 1 and 2 ... decide polynomial growth" (imprecision/overclaim).** s6 paragraph after prop:subexp; also
   "decided exactly" in rem:dichotomy, intro, abstract. Steps 1-2 skip the cusp class of infinity: the condition
   a(n)=0 for n+alpha<0 is needed (comp:discover includes it). The decision also needs step 1 to find a group (13
   census quotients end with U at the index cap). Fix the wording.
5. **Discovery mode "finds" the pattern without qualification (overclaim).** Abstract, intro, rem:open(2). It finds
   it only when no class is H or U (e.g. 1^5 2^2 3^-3: true period 6, output +-H of period 3; 2601 census quotients
   unresolved). Qualify.
6. **comp:discover last paragraph omits other outcomes**: `?` (no threshold / sign undecided at working precision),
   `too fine` (> 2000 leaves), `error`. Add "and every leaf with a main group has a threshold"; mention the leaf cap.
7. **§5.5 opening paragraph.** "all terms with k<=K0 vanish on it" should be "the amplitudes of all groups vanish";
   "the second can be removed by enlarging K0" is not literally true. State what the theorem does: only groups of
   rate > sqrt(mu*)/(K0+1) are main groups; every failure becomes a leaf without a main group.
8. **Statement of thm:dichotomy.** r, s used without introduction (add "for any fixed r,s>0"); "decided by exact
   computation" needs eps^2 in Q; state the leaf version for any class on which every group of rate > eps has its
   nonvanishing moduli dividing M and zero amplitude.
9. **cor:lower needs mu* > 0** (forced by its hypothesis). Add a sentence.
10. **prop:subexp(b), w<0**: in fact G_r = 0 (the product in lem:valence is a holomorphic level-one form of negative
    weight). Classes H always have w >= 0. Typo: "for N >= 1" uses y=1/N < sqrt3/2, i.e. N > 2/sqrt3.
11. **Abstract**: "Three rows have residue classes of polynomial growth" vs six rows of Table A.1 in prop:discover(a).
    Title fine (BHHK's Table 1 is captioned "The list of conjectures").
12. **Caption of tab:v1**: row 10's 73183 comes from comp:v1(b), not discovery (discovery's exact range stops at
    30000 < n1 = 86169; CSV value 29995); "--" undefined.
13. **Intro**: c is both the exponent in O(N^c e^{4 pi eps sqrt N}) and the rate in |a(n)| >= e^{c sqrt n}.
14. **Merged classes can overlap** (coarse_classes; e.g. 1^3 3^-1 4^-3 with (4,2), (6,2), (6,4)); harmless (0 proves
    vanishing on the intersection; overwrite by H/U is conservative), but "coarsest residue classes" reads like a
    partition.
15. **rem:dichotomy**: "grows at most like e^{4 pi eps sqrt N}" should say "up to a factor N^c"; name Table A.1.

## Checked and found correct
- thm:dichotomy: preamble (rate > eps gives k <= K0, so k | P0 | M); case (a) (H1)-(H3); case (b) (N >= s K0^2
  gives Q >= K0; slow terms f(y) <= f(4 pi eps sqrt N) + f0, |K| <= k rho_g |c|, at most sqrt(N/s) values of k per
  pair; Bessel bound on y >= y_mu >= y_min incl. half-integral w<0; E_P, E_R polynomial in sqrt N); leaf version.
- cor:lower; the period divides M'.
- prop:subexp(a) and (b) (finite image of chi_j, finite index, lem:translates, phi_g expansions, infinity via
  (1 0; m 1), |C tau' + D|^2 bounds, Fourier extraction, final bounds); the converse once the condition at infinity
  is included.
- discover.py vs text: exact floor; every main group satisfies (H3) (asserted in the rerun); cap 720; refine mirrors
  subclasses (independent copy gave identical leaves); k_req; N0_for verified; n1 exact; leaf signs from balls
  excluding 0; Nx = min(max(n1,2000),30000); last exception over classes +,-,0; holomorphy and zero tests exact;
  least period and status logic. Nothing in a proof decided in floating point.
- Data: full rerun matches the CSV for all 468 rows; merged classes cover exactly the residues without main group;
  v1_table.tex matches the CSV for all 21 rows (stars on rows 9, 15, 17, 20); plain-integer recurrence checks of
  1^-1 2^2 3^-1 (++0, n <= 600), 1^1 2^-1 4^1 5^-2 (+-0-0, n <= 600), 1^7 2^-3 3^-4 4^-3 5^1 (last exception 1511
  to n = 1700 >= n1 = 1693); row 15: a(30000) is itself an exception; two of the 18 false rows purely periodic.

## Not checked
The census subsection and the census numbers in the abstract, intro and rem:dichotomy (including census groups);
earlier material except where the new material depends on it; the "first violation" column of tab:v1; coefficients
beyond 30000 for the starred rows; the discovery step of repro/run_all.py.
