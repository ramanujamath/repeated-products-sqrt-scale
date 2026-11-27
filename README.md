# Repeated products near the square-root scale


Multiply the integers N, N+1, …, N+H in pairs (squares allowed). There are C(H+2, 2) pairs, but some
products coincide. The *deficit* D(N,H) is the number of pairs minus the number of distinct products.
The paper proves:

- **Theorem 1.1.** For fixed λ > 0 and H = ⌊λ√N⌋,
  D(N,H) = √N · G(λ) + O_λ(N^{1/3} log N), where G is an explicit finite sum.
  G(λ) = 0 for λ ≤ 2 and G(λ) > 0 for λ > 2.
- **Theorem 1.2.** A bound for triples of equal products, uniform in λ.
- **Theorem 1.3.** If H/√N → ∞ and H ≤ N^{1/2+δ} for a fixed δ < 1/27, then
  D(N,H) = (H³/N)(π⁻² log(H/√N) + κ + o(1)), where κ = (6γ−11)/(36ζ(2)) − ζ′(2)/(12ζ(2)²) ≈ −0.0984.
- **Corollary 1.4.** In both regimes almost every repeated product has exactly two factorizations.

The coefficient is

  G(λ) = Σ_{t < λ²/4} ρ(t) t^{−1/2} F(λ/√t),  F(z) = z log((z+√(z²−4))/2) − √(z²−4),

where ρ(t) is the number of pairs (a, b) mod t with t | ab.

## Contents

| Path | What it is |
|---|---|
| `paper/repeated_products.tex`, `.pdf` | Rewritten manuscript (definitions made explicit, notation untangled, author details, numerical section) |
| `AUDIT.md` | Audit of the submitted version: what was checked, findings, and the old-to-new numbering map |
| `verification/` | Python scripts that check the paper's identities and main term |

## Verification

Requires Python 3 with `numpy` and `scipy`.

```bash
cd verification
python3 run_all.py        # all checks, under a minute
```

| Script | Checks |
|---|---|
| `check_combinatorics.py` | Lemma 2.1 bijection, formula (2.3) for 𝒞_t, Props 2.2–2.3, Cor 1.4 inequalities, against brute force |
| `check_main_term.py` | D(N,H) versus √N·G(λ) for N up to 10¹⁰ (exact counts); triples; λ up to 12 |
| `check_coefficient.py` | F, F′ = arcosh(z/2), the integrals of §4, ρ(n)/n identity, κ, Theorem 4.1 up to λ ≈ 2000 |
| `check_triple_algebra.py` | Every algebraic identity of §3 (by automatic differentiation) and the bounds on I_t |
| `check_fourier.py` | The truncated Fourier expansion (Lemma 3.3) uniformly in a and θ |

The exact counts use the pair parametrization. Each pair of representations is listed from its
triple (t, s, u), and pairs are grouped by their product. The hash used for grouping is checked
exactly, so the results are exact integers, and brute force confirms them for small N.

### Sample output (`check_main_term.py`)

| λ | N | D(N,H) | √N·G(λ) | 𝒯(N,H) | (D − √N G)/N^{1/3} |
|---|---|---|---|---|---|
| 2.5 | 10¹⁰ | 23 174 | 23 286.8 | 0 | −0.052 |
| 4 | 10¹⁰ | 318 023 | 317 803.8 | 3 | 0.102 |
| 6 | 10¹⁰ | 1 870 961 | 1 870 079.8 | 110 | 0.409 |
