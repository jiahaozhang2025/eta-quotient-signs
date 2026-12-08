# Automated proof of periodic sign patterns for eta quotients of weight ≤ −1/2

Status labels follow the handoff rules: **proved** (complete argument here), **computer-checked**
(rigorous interval or exact computation), **cited** (a published theorem, quoted from BHHK), **check**
(numerical evidence only).

## 0. Setting and statement

Let F(q) = ∏_{d} (q^d;q^d)_∞^{e_d} = Σ_{n≥0} a(n) qⁿ with d ∈ {1,…,5}, weight w = Σ e_d / 2,
ν := 1 − w, α := Σ d e_d / 24, and N := n + α. In this document **w ≤ −1/2, i.e. ν ≥ 3/2**.

**Theorem (per row).** Let P be the listed period and s_r ∈ {+,−} the listed signs (no zeros). If the
certificate of §5 succeeds with threshold n₀ ≤ 10⁴ + 1, then sgn a(n) = s_{n mod P} for all n ≥ 0.

## 1. Expansion at the cusps (proved, standard)

Let P(q) := 1/(q;q)_∞. For gcd(h,k)=1, Re z > 0, q = e^{2πi(h+iz)/k}, and h h' ≡ −1 (mod k),

  P(q) = ω_{h,k} z^{1/2} exp(π(1/z − z)/(12k)) P(q₁),  q₁ = e^{2πi(h'+i/z)/k},  ω_{h,k} = e^{πi s(h,k)}   (T)

with s(h,k) the Dedekind sum. This is Apostol, *Modular functions and Dirichlet series*, Thm 5.1 (Rademacher's
form of the η transformation; BHHK (2.2)–(2.3)).

For q^d: with g = gcd(d,k), h_d = dh/g, k_d = k/g, z_d = dz/g we have q^d = e^{2πi(h_d+iz_d)/k_d} and
gcd(h_d,k_d)=1. Applying (T) to each factor (q^d;q^d)_∞^{e_d} = P(q^d)^{−e_d}:

  F(q) = z^{−w} e^{πΔ(k)/(12kz)} e^{πSz/(12k)} ψ_{h,k} ∏_d P(q₁^{(d)})^{−e_d},

  Δ(k) = −Σ_d e_d g²/d, S = Σ_d d e_d = 24α, ψ_{h,k} = ∏_d ω_{h_d,k_d}^{−e_d} (d/g)^{−e_d/2},
  q₁^{(d)} = e^{2πi h_d'/k_d} e^{−2π g²/(dkz)},  h_d h_d' ≡ −1 (mod k_d).

Expanding ∏_d P(x_d)^{−e_d} = Σ_j c_j ∏ x_d^{j_d} (a product of one-variable series, so c_j = ∏_d c_{d}(j_d)),
the term j carries exp(2πμ/(kz)) with **μ = Δ(k)/24 − Σ_d j_d g²/d**. The *principal part* at h/k consists of the
terms with μ > 0. It depends on k only through g_d = gcd(k,d), i.e. through gcd(k, lcm d).

## 2. Exact formula (cited, with a computer check of the bookkeeping)

Zuckerman's theorem (H. Zuckerman, Trans. AMS 45 (1939) 298–321, Thm 1; restated as BHHK Theorem 2.2 for weight
κ ∈ −½ℕ₀, where κ is the weight itself and the Bessel order is 1 − κ) gives, in the normalization of §1
(F((h+iz)/k) = ψ z^{−w} ⋯, the convention of Apostol Thm 5.1), with ν = 1 − w ≥ 3/2 and n + α > 0:

  a(n) = N^{−ν/2} Σ_{k≥1} Σ_{j: μ_{k,j}>0} (2π/k) μ^{ν/2} I_ν(4π√(μN)/k) K_{k,j}(n),
  K_{k,j}(n) = c_j ρ_k Σ_{h mod k, (h,k)=1} exp(πi φ_{h,j}(n)),  ρ_k = ∏_d (d/g)^{−e_d/2},
  φ_{h,j}(n) = −Σ_d e_d s(h_d,k_d) + 2 Σ_d j_d h_d'/k_d − 2nh/k.

*Computer-checked:* summing this over k ≤ 60–120 reproduces the exact integers a(n) for p(n) (Rademacher's
formula), for f1/f5² (including its exact zeros) and for f1/(f2² f3³) (`scripts/zuckerman.py`). For ν > 1 the
series converges absolutely, since |K_{k,j}| ≤ φ(k) ρ_k |c_j| and I_ν(y) = O(y^ν) as y → 0.

*Normalization caveat (found in review, 2026-12-06; not checked by me independently).* BHHK write the cusp
expansion as F((h+iz)/k) = χ(−iz)^{−κ}F_ρ(⋯). The reviewer reports that inserting that convention literally into
the printed Theorem 2.2 gives e^{πi/4}·p(n) for F = 1/η: the printed constant seems to lack the factor i^κ that
the circle-method integral of (−iz)^{−κ}e^{A/z+Bz} produces. The formula above uses z^{−w} instead of (−iz)^{−κ}
and is the one confirmed numerically, so the certificates do not depend on the printed constant. Mapping to BHHK:
(n+α)^{(κ−1)/2} = N^{−ν/2}, (|m+α_{h,k}|/c_k)^{(1−κ)/2} = μ^{ν/2}, I_{1−κ} = I_ν; BHHK's phase e^{−2πiαh/k}
cancels against the q^α factor, and their Lemma 2.1 is the q^d transformation of §1.

## 3. Bessel bounds (proved)

DLMF 10.32.2: for ν > −1/2 and y > 0, I_ν(y) = (y/2)^ν/(√π Γ(ν+1/2)) ∫_{−1}^{1} e^{yt}(1−t²)^{ν−1/2} dt.

**(U)** For ν ≥ 1/2 and y > 0: I_ν(y) ≤ e^y/√(2πy).
*Proof.* With t = 1 − s, 1 − t² = s(2−s) ≤ 2s, so the integral is at most
e^y ∫_0^∞ e^{−ys} (2s)^{ν−1/2} ds = e^y 2^{ν−1/2} Γ(ν+1/2) y^{−ν−1/2}. Multiply by the prefactor. ∎

**(U0)** For ν ≥ 0 and y ≥ 0: I_ν(y) ≤ (y/2)^ν e^y / Γ(ν+1).
*Proof.* I_ν(y) = Σ_m (y/2)^{2m+ν}/(m! Γ(m+ν+1)) and Γ(m+ν+1) = Γ(ν+1)∏_{i≤m}(ν+i) ≥ Γ(ν+1) m!, so
I_ν(y) ≤ (y/2)^ν/Γ(ν+1) Σ_m (y/2)^{2m}/(m!)² ≤ (y/2)^ν/Γ(ν+1) (Σ_m (y/2)^m/m!)². ∎

**(L)** For ν ≥ 1/2 and x ≥ x₀ ≥ 1: I_ν(x) ≥ e^x/√(2πx) · ℓ(x₀), with
ℓ(x₀) = (1 − 1/(2√x₀))^{ν−1/2} · P(ν+1/2, √x₀) and P the regularized lower incomplete gamma function.
*Proof.* Keep only t ∈ [1−s₀, 1] with s₀ = x^{−1/2} ≤ 1. There 1 − t² = s(2−s) ≥ s(2−s₀), so the integral is
≥ e^x (2−s₀)^{ν−1/2} ∫_0^{s₀} e^{−xs} s^{ν−1/2} ds = e^x (2−s₀)^{ν−1/2} x^{−ν−1/2} γ(ν+1/2, √x).
Multiplying by the prefactor gives e^x/√(2πx) · (1−s₀/2)^{ν−1/2} P(ν+1/2, √x). Both factors increase with x. ∎

## 4. Exact vanishing tests (proved)

Every K_{k,j}(r) is c_j ρ_k times a sum of roots of unity Σ_h ζ_{2D}^{a_h}. It vanishes iff the polynomial
Σ_h X^{a_h} is divisible by the cyclotomic polynomial Φ_{2D}(X). This is decided exactly over ℤ.
Tied terms (equal μ/k²) share the factor 2π(μ/k²)^{ν/2}, and the rest k^{ν−1} ρ_k c_j has the form q√m
(q ∈ ℚ, m squarefree). Writing √m in ℚ(ζ_{4m}) via √2 = ζ₈ + ζ₈^{−1} and the quadratic Gauss sum
g_p = Σ_a (a/p) ζ_p^a = √p or i√p for p ≡ 1 or 3 (mod 4) (Gauss's sign theorem), a combination of tied terms
vanishes iff its image in ℚ(ζ_M) is zero, again a cyclotomic divisibility test.
*Computer-checked:* the √m representations reproduce √m numerically for m ≤ 30.

## 5. The certificate (proved inequality chain; constants computer-checked in Arb)

For a residue r with listed sign s, split n ≡ r (mod P) into subclasses n ≡ r₂ (mod M). On each subclass let G
be the fastest group of tied terms (common rate R = √μ/k) whose combination
Λ = Σ_{t∈G} (2π/k) μ^{ν/2} K_t(r₂) is nonzero, with every faster group vanishing *identically* on the subclass
(§4). Require sgn Λ = s. With x = 4πR√N, the exact formula gives

  |a(n) N^{ν/2} − Λ I_ν(x)| ≤ Err(N) := (a) + (b),

* (a) the explicit slower terms with k ≤ K₀ (K₀ = 60): Σ_t (2π/k_t) μ_t^{ν/2} max|K_t| · I_ν(λ_t x),
  λ_t = rate_t/R < 1, bounded with (U);
* (b) all terms with k > K₀, for each class of gcd(k, lcm d) and each principal term (μ, c_j), summed over all
  k > K₀ with |K| ≤ k ρ |c_j|:
  for K₀ < k < 4π√(μN), use (U) and y ≤ y_{K₀+1} = λ_tail x (λ_tail = √μ/((K₀+1)R) < 1 is checked), with at
  most 4π√(μN) terms; for k ≥ 4π√(μN), use (U0) with y ≤ 1 and Σ_{k≥K} k^{−ν} ≤ K^{−ν} + K^{1−ν}/(ν−1).

Divided by the lower bound |Λ| ℓ(x₀) e^x/√(2πx) from (L), this gives f(N) = Σ_i A_i x^{b_i} e^{−β_i x} / ℓ(x₀)
with β_i > 0. Each summand decreases for x ≥ b_i/β_i. The script finds the least N₀ with x(N₀) ≥ max(1, b_i/β_i)
and f(N₀) < 1, evaluated in Arb ball arithmetic (200 bits). Then |a(n) N^{ν/2} − ΛI_ν(x)| < |Λ| I_ν(x), so
sgn a(n) = sgn Λ = s for all n in the subclass with N ≥ N₀.

The row's n₀ is the maximum over subclasses of ⌈N₀ − α⌉. Every n < n₀ is covered by the exact computation
(python-flint integer arithmetic) of all a(n), n ≤ 10⁴, in `data/rows_v2025_10000.csv`.

## 6. What is not verified
- §2 relies on Zuckerman's theorem as stated by BHHK. I did not read Zuckerman's paper; the statement and its
  hypotheses are taken from BHHK Thm 2.2. The numerical reproduction of exact integers checks my reading of the
  normalization, but it is not a proof of it.
- Independent review (2026-12-06; findings in `review_findings.md`): no gap found. §1–§5 were re-derived and
  re-tested numerically, all 175 certificates were rerun, and negative controls (wrong v1 patterns) fail as they
  should. Its four minor findings have been fixed, and the batches were rerun afterwards.
- Floating point appears only in `predict.py`, which is not part of the proof. `certify.py` uses exact rationals,
  exact cyclotomic tests and Arb balls.
