# Audit of "Repeated products near the square-root scale"

Audited version: `261123-anon-v1.pdf` (submitted to Acta Math. Hungar., 23 Nov 2026).
Equation, lemma and theorem numbers below refer to **that** version. The rewritten
manuscript in `paper/` numbers results by section; the table at the end lists both numberings.

## Verdict

I found no mathematical error that affects any stated result. Every identity I could test
was confirmed, either exactly or to rounding error. The numerics match the main theorem
closely. The issues listed below are an indexing slip, a nonvanishing argument that can be
replaced by a simpler one, overloaded notation, and a few places where the exposition skips
steps. The rewrite fixes all of them.

The analytic heart of the paper, the triple bound of Section 3 (Theorem 2), was checked
line by line for its exponent bookkeeping and its algebraic identities. The size estimates
on exponential sums that it relies on (second-derivative test, Erdős–Turán, Koksma) are
standard and were not re-proved. Its hypothesis √N ≥ C₁λ¹² is far beyond numerical reach,
so the scripts can only test Section 3's algebra and its inputs, not Theorem 2 itself.

## What was checked, and how

| Item | Method | Result |
|---|---|---|
| Lemma 4 (bijection with triples (t,s,u)), inequality (7) | exhaustive comparison with all pairs a<b≤c<d, ad=bc, for 7 intervals | exact match |
| Formula (8) for C_t(N,H) | against brute force, 400 random (N,H) with N ≤ 4000 | exact match |
| Exact D, C, T, B₂, B≥3 from the pair parametrization | against brute force, 400 random (N,H) | exact match |
| Proposition 5 (multiplicity bound, both thresholds) | 400 random (N,H) | holds |
| Proposition 6 (0 ≤ C − D ≤ T), Corollary 12 inequalities (44) | 400 random (N,H) | hold |
| ρ(t) = Σ gcd(a,t), multiplicative formula ρ(pᵏ) = (k+1)pᵏ − kpᵏ⁻¹ | t ≤ 2000 | exact match |
| Theorem 1: D(N,H) − √N G(λ) | N = 10⁶ … 10¹⁰, λ ∈ {1.5, 2, 2.5, 2.8, 3, 4, 5, 6} | error/N^{1/3} ≤ 3.3 in all cases, ≤ 0.5 for N = 10¹⁰ |
| D = 0 for λ ≤ 2; T = 0 and D = C for λ ≤ 2√2; G = F there | same grid | exact |
| Integral ∫_α^1 (z/x − 1 − 1/x²)dx = F(z), and 1/z ≤ α | quadrature | error < 10⁻¹³ |
| F′(z) = arcosh(z/2), F(2+ε) = (2/3)ε^{3/2} + O(ε^{5/2}) | numerics | confirmed; next coefficient is −1/60 |
| (13), discriminant expansion of §3.2 | exact rational arithmetic, 20 000 random cases | exact |
| P = x²g², (16), (21), B′ = (t/2)A′W′, (32), the polynomial Q of §3.4 | Taylor-jet (automatic) differentiation, 3000 random points | confirmed to 10⁻⁷ or better |
| Lemma 9: formula for Φ″ with H_P and N_Q; degree bounds | jets + polynomial arithmetic | confirmed |
| Bounds (15), (17), (29), (32) on I_t | dense grids, λ ∈ {3, 5, 12, 40}, all t, three h per t | hold |
| (28) Fourier truncation, uniform in a with \|a\| ≤ P₀/2 | sampling incl. θ at and near integers, P₀ ≤ 1024 | error/E_{P₀}(θ) ≤ 1.05 |
| a(n) = ρ(n)/n = Σ_{k\|n} μ(k)τ(n/k)/k; estimate (42) | n ≤ 2·10⁵ | exact; remainder/√x ≤ 0.41 |
| Beta-type integrals in §4; κ = b₀/12 − 2a₀/9; a₀/6 = 1/π² | quadrature, ζ′(2) by Euler–Maclaurin | confirmed; κ = −0.0983967677… |
| Theorem 11 | λ up to 1999 | (G − main)/λ² = 0.124/λ → 0 (see remark R3) |
| Exponent bookkeeping in (12), (34)–(40), (43), Theorem 3 | by hand | consistent |

Scripts: `verification/` (run `python3 run_all.py`; takes under a minute, needs numpy and scipy).

## Findings

### F1. Off-by-one between (14) and §3.2 (minor; fixed)
(14) writes u = ⌈tN/s⌉ + k. But §3.2 sets z = k − {Rf(x)} with Rf(x) = tN/s, which
corresponds to u = **⌊**tN/s⌋ + k. The two differ when tN/s ∉ ℤ. Nothing is lost if we take
u = ⌊tN/s⌋ + k with 0 ≤ k ≤ ⌊λ²⌋ + 1, which still satisfies k ≤ 2λ² for λ ≥ 2. The rewrite
uses this form throughout.

### F2. Lemma 9: the nonvanishing argument can be replaced by a degree count (simplification; done)
To show that the polynomial (27) is not identically zero, the paper argues that P is
squarefree and compares multiplicities. A one-line argument suffices. (y x³ − 2α)² P⁵ has
degree exactly 26, with leading coefficient y² ≠ 0. Meanwhile β H_P P + x³ N_Q has degree
at most 12, so its square has degree at most 24. The multiplicity argument is also correct
(a factor of P that also divides yx³ − 2α gets multiplicity 7, which is still odd), but it
is longer. The rewrite uses the degree count.

### F3. Overloaded notation (presentation; fixed)
Many symbols carry two or more meanings, sometimes on the same page:
- `w`: u-length w(s) in Theorem 7 and curvature ratio w(x) = g″/f″ in §3;
- `L`: L_s in (8), sequence length in (10), L = λ²/t, L(x) in (22), L_{t,h} in §3.6;
- `S`: dyadic scale in Theorem 7, the sum of a representation in §3.1, and S_j;
- `d`: the largest factor d, and the gap function d(x) = w − A;
- `A`: the function A(x) of §3 and the summatory function A(x) of §4;
- `B`: partial-sum bound, B(x), B₂;
- `C`: constants and C(N,H); `M`: product count M(N,H) and upper curvature bound M in Lemma 9.

The rewrite renames these. Pair and triple counts become 𝒞(N,H) and 𝒯(N,H); the bounds in
(8) become u_s^±; the u-length becomes ℓ_t(s); the gap becomes σ(x); the summatory function
becomes 𝒜(x); the representation sum becomes Σ; the Fourier cutoff becomes K₀; the level
cutoff becomes Ω_{t,h}; and so on.

### F4. Places where the exposition compresses steps (presentation; expanded)
- §2.2 "Integrating the interval discrepancy …" is Koksma's inequality. The rewrite states it
  explicitly with its hypothesis (bounded variation).
- Theorem 7: the PDF text renders "s ≤ √t·R" in a way that reads as "s ≤ tR". The rewrite
  writes s ≤ R√t, which equals √(tN), and explains why u ≥ s holds automatically there.
- The definitions of the four frequency regions in §3.6 and the role of b were hard to
  follow. The rewrite gives each region a displayed definition and one sentence saying why
  its curvature or amplitude bound holds.
- Theorem 3: the hypothesis of Theorem 2 needs only δ < 1/24. The stronger condition
  δ < 1/27 is what makes λ^{9/2}N^{−1/6} → 0. The rewrite says this explicitly.

### F5. Data-availability statement (update)
It says verification code is "available from the author on request". It can now point to
this repository.

### F6. References
Every reference was checked for existence, and the reference details I could confirm are
correct. The Chan preprint (arXiv:2507.07094, 9 July 2025) and Afifurrahman–Corrigan
(Mathematika 72 (2026), e70060) are as cited. I could not check the theorem number "3.26"
in Dick–Pillichshammer, so the rewrite also cites Kuipers–Niederreiter for the Erdős–Turán
and Koksma inequalities. Please confirm the Dick–Pillichshammer theorem number before resubmitting.

## Remarks (not errors)

**R1. The triple count is much smaller than the bound.** For fixed λ ≤ 6, T(N,H) stays
between 0 and about 110 as N runs from 10⁶ to 10¹⁰, far below N^{1/3}. For λ = 8, 10 and 12,
T/N^{1/3} *decreases* as N grows. So the bound (3) is far from sharp. The real size of
D − √N G(λ) comes from the pair count (Theorem 7), not from triples.

**R2. The pair error.** Normalized by N^{1/3}, the error C − √N G(λ) fluctuates in sign,
with absolute value mostly below 1. This is consistent with Theorem 7. The data do not
suggest that the exponent 1/3 is sharp, nor do they rule it out.

**R3. Theorem 11 is not sharp.** Numerically G(λ) − λ³log λ/π² − κλ³ ≈ 0.124λ for
10 ≤ λ ≤ 2000, so the true remainder appears to be O(λ) rather than O(λ²). The stated
O(λ²) is correct and is all that Theorem 3 needs. A third term could be stated as an open
remark.

**R4. Constants.** κ = (6γ − 11)/(36ζ(2)) − ζ′(2)/(12ζ(2)²) = −0.09839676773…, with
ζ′(2) = −0.93754825431584….

## Numbering map (submitted → rewrite)

| Submitted | Rewrite |
|---|---|
| Theorems 1, 2, 3 | Theorems 1.1, 1.2, 1.3 |
| Lemma 4, Props 5, 6 | Lemma 2.1, Props 2.2, 2.3 |
| Theorem 7 | Theorem 2.4 |
| Lemmas 8, 9, 10 | Lemmas 3.1, 3.2, 3.4 |
| Fourier expansion (28) | Lemma 3.3 |
| Theorem 11 | Theorem 4.1 |
| Corollary 12 | Corollary 1.4 (stated in §1, proved in §5) |
