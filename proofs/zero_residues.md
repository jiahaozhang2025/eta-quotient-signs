# Exact proof of the zero residues (all 79 rows with a 0 in the pattern)

**Result (proved, with computer-checked finite verifications; run 2026-12-06).** For each of the 79 rows of Table 1
whose pattern contains 0 (50 open rows, 29 rows proved by JYZ), every coefficient a(n) with n in a zero residue class
vanishes identically. Script: `scripts/zero_proof.py`; batch: `scripts/batch_zero.py` → `data/zero_proofs.csv`,
`data/zero_proofs.log`. Running all 79 rows takes about 2 minutes.

This part does **not** use Zuckerman's exact formula. It uses only:
- the η transformation law (Apostol, *Modular Functions and Dirichlet Series*, Thm 3.4);
- Schreier's lemma;
- the valence formula for SL₂(ℤ).

Consequence for the open rows:
- The 37 open rows with zero residues and weight ≤ −1/2 are now **fully proved**: their nonzero residues are
  certified in `certified_rows.md` (table C), conditional on Zuckerman.
- For the 13 open rows with zero residues and weight ≥ 0, only the zero residues are proved.

## Setting
- G(τ) = ∏_d η(dτ)^{e_d} = q^α F(q), with F = Σ a(n)qⁿ.
- Weight w = Σe/2; L = lcm of the d; P = period.
- For a residue r mod P:
  G_r(τ) := Σ_{n≡r (P)} a(n) q^{n+α} = (1/P) Σ_{j=0}^{P−1} e^{−2πij(r+α)/P} G(τ + j/P).

## Step 1: a group on which G_r is modular (proved; generators checked by computer)

1. Let Γ' = Γ₀(M) ∩ Γ₁(Q) with lcm(L, P²) | M and P | Q | M.
2. For γ = (a b; c d) ∈ Γ', the matrix γ_j := T^{j/P} γ T^{−j/P} = (a + jc/P, ·; c, d − jc/P) is integral. It lies in
   Γ₀(L), because P² | c, L | c and a ≡ d (mod P).
3. Hence G(γτ + j/P) = v(γ_j)(cτ+d)^w G(τ + j/P), where v is the multiplier of G on Γ₀(L).
4. For c > 0, v(γ) = ∏_d exp(πi e_d[(a+d)/(12c/d) − s(d, c/d) − 1/4]), with s the Dedekind sum (Apostol Thm 3.4,
   applied to (a, db; c/d, d)).
5. Since γ_j has the same trace and the same lower-left entry as γ:
   χ_j(γ) := v(γ_j)/v(γ) = exp(πi Σ_d e_d [s(d, c/d) − s(d − jc/P, c/d)]).
   For c < 0, replace γ by −γ; the branch factor e^{πiw} cancels in the ratio.
6. All translates G(· + j/P) share the automorphy factor (cτ+d)^w, since c(τ + j/P) + (d − jc/P) = cτ + d. So each
   v_j(γ) := v(γ_j) satisfies the same cocycle relation v_j(γγ') = v_j(γ)v_j(γ')σ_w(γ,γ'), with σ_w independent of j.
   This uses G(· + j/P) ≢ 0. Dividing the j-th relation by the j = 0 one shows that χ_j is a character of Γ'. So
   χ_j ≡ 1 on Γ' once it is 1 on a generating set.
7. `zero_proof.py` enumerates the right cosets of Γ' in SL₂(ℤ) (bottom rows mod M up to units ≡ 1 mod Q). It takes
   Schreier generators with respect to S and T, and checks χ_j = 1 exactly, in rational arithmetic, for all of them
   and all j.
8. Then G_r(γτ) = v(γ)(cτ+d)^w G_r(τ) on Γ'.
9. Groups tried: M ∈ lcm(L,P²)·{1,2,3,4,6,8,12,24}, Q ∈ P·{1,…,24}, smallest index first. The first group that
   passes is used: index between 24 and 55 296.

*Numerical cross-check (not part of the proof).* The transformation law G_r(γτ) = v(γ)(cτ+d)^w G_r(τ) was evaluated in
mpmath from the η-product, at points with Im τ = 1/|c|. It holds to relative error ≤ 3e−26 for every residue r of
`1^2 2^-1 5^-2`, `1^3 5^-1` and `1^8 2^-7 3^-8`.

## Step 2: no principal parts at any cusp (proved; exact cyclotomic check)

1. Cusp classes of Γ' are the orbits of the cosets under right multiplication by T and −I. One representative a/c
   is taken per class.
2. With a/c + j/P = m_j + h_j/k_j (reduced) and the cusp expansion of method.md §1:
     G_r(a/c + iz'/c) = e^{2πiαa/c} z'^{−w} [ Σ_λ C_λ e^{2πλ/z'} + O(1) ]   (z' → 0⁺),
   where C_λ = (1/P) Σ_{j,t: μ_t c/k_j² = λ} e^{−2πijr/P} ψ_{h_j,k_j} (k_j/c)^{−w} c_t e^{2πiΘ_t}.
3. This vertical line suffices. Let σ = (a b; c d) ∈ SL₂(ℤ).
   - (G_r|σ)(−d/c + it) is a constant times z'^{w} G_r(a/c + iz'/c), with z' = 1/(ct).
   - G_r|σ is quasi-periodic under τ ↦ τ + h, for h the cusp width. So it is e^{2πiκτ/h} times a Laurent series in
     q^{1/h}.
   - That series has only finitely many negative terms: G_r|σ is a finite sum of η-quotients composed with rational
     upper-triangular maps.
   - Each negative term grows along the vertical line at its own exponential rate. Exponentials with distinct
     positive rates are linearly independent modulo O(1).

   Hence G_r is holomorphic at the cusp (no negative exponents in its expansion there) iff C_λ = 0 for every λ > 0.
4. Each C_λ is a sum of terms (rational)·√(rational)·(root of unity). It is tested for zero exactly by reduction modulo
   the cyclotomic polynomial, with √m written as Gauss sums (as in `certify.py`, method.md §4).
5. The cusp ∞ is covered by Step 3.

## Step 3: from holomorphic to zero (proved; finite coefficient check)

1. f := G_r^{24} has integral weight 24w and trivial multiplier on Γ'. Indeed v^{24} = 1, because
   G^{24} = ∏ Δ(dτ)^{e_d} is modular on Γ₀(L) with trivial character.
2. f|γ is holomorphic at ∞ for every γ ∈ SL₂(ℤ), i.e. ord_∞(f|γ) ≥ 0.
   - For finite cusps this is Step 2.
   - For the cusp ∞ it is the coefficient check in 5 below, which includes every n with n + α < 0.
   - Both pass to all of SL₂(ℤ), because f is Γ'-invariant and the checks cover one representative of every cusp
     class.
3. Let μ = [SL₂(ℤ):Γ'] and Φ := ∏_{i=1}^{μ} f|γ_i over coset representatives. Then Φ is a holomorphic modular form for
   SL₂(ℤ) of weight 24wμ, with ord_∞Φ ≥ ord_∞f = 24·min{n+α : a(n) ≠ 0, n ≡ r}.
4. By the level-1 valence formula, a nonzero Φ has ord_∞Φ ≤ max(0, 2wμ). (For weight < 0, Φ = 0; for weight 0, Φ is
   constant.)
5. So if a(n) = 0 for every n ≡ r with n + α ≤ max(0, wμ/12), then Φ = 0, hence f = 0, hence G_r = 0.
6. That finite check is done with exact integer coefficients. For w ≤ 0 it only concerns n + α ≤ 0. The largest
   bound needed is n + α ≤ 384, for the JYZ row `1^-3 2^9 3^1 4^-6` (w = 1/2, μ = 9216); over the 50 open rows it is
   60 (`1^5 2^-3 4^1 5^-1`, w = 1, μ = 720). (Corrected 2026-12-07; this said 96 before.) Since −I ∉ Γ' and f|(−g) = f|g, the bound could be halved
   (index in PSL₂). The code keeps the conservative bound.

## Controls
- **Negative controls.**
  - A nonzero residue (r = 1 for `1^3 5^-1`) is rejected, because C_λ ≠ 0 at the cusp 0.
  - A stronger control exercises the other cusps: `1^4 2^-4 3^-4` with P = 5, r ∈ {1,2,3,4}, w = −2. It passes the
    coefficient check and the cusp 0, and is rejected at the cusp −1/2 (λ = 1/9).
- **Floating-point precursor:** `scripts/zero_cusps.py` found, at all cusps with c ≤ 40, vanishing principal parts for
  zero residues and nonvanishing ones for nonzero residues.
- **JYZ rows:** all 29 have their zero residues proved by the same code.

## Not verified
- **Independent adversarial review (2026-12-06): no gap found.** The reviewer:
  - re-derived the multiplier and the conjugation;
  - proved that the coset canonical form is exact, and that the Schreier generators generate Γ';
  - counted cusps independently for all 22 (M, Q) pairs used, and checked the representatives are pairwise
    inequivalent and cover every class;
  - checked χ_j on 30 random elements per group for 20 rows, including groups where χ fails, where the
    transformation law really does fail numerically;
  - reproduced C_λ with independent float code (agreement to 1e−81);
  - compared with direct η-product evaluation near every cusp with c ≤ 60 for two rows;
  - ran mutation tests: breaking any phase or factor makes most zero residues fail;
  - ran 45+ negative controls, all rejected, and a full rerun of the 79 rows with identical results.

  Its findings were presentation points (Steps 1.6, 2.3 and 3.2 now spell out the argument; stronger negative
  control added) and two plain `assert`s, now explicit errors. Not checked by the reviewer:
  - Apostol Thm 3.4 and the valence formula, taken as textbook results;
  - numerics for the largest groups (index ≥ 2304), which are covered by the exact checks and the cusp counts.
- The coset and cusp enumeration has been sanity-checked:
  - the coset count equals the index formula for every group used;
  - for Γ₁(N) with N ∈ {5, 7, 8, 9, 10, 12, 15, 16, 18, 20, 24, 25, 36}, the cusp count equals
    ½Σ_{d|N}φ(d)φ(N/d).
