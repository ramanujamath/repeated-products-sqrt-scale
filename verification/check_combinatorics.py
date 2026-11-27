"""Section 2 checks: Lemma 4, formula (8), Propositions 5-6, Corollary 12.

Everything is compared with a direct listing of all products, so these are
exact integer checks.
"""

import math
import random

from common import (brute_multiplicities, check, pair_counts_formula8,
                    pair_statistics, rho_direct, rho_table,
                    stats_from_multiplicities)


def lemma4_bijection(N, H):
    """Rebuild every pair of representations from (t,s,u) and compare."""
    r = brute_multiplicities(N, H)
    lo, hi = N, N + H
    # all pairs of distinct representations, written as a<b<=c<d, ad=bc
    reps = {}
    for a in range(lo, hi + 1):
        for b in range(a, hi + 1):
            reps.setdefault(a * b, []).append((a, b))
    direct = set()
    for m, lst in reps.items():
        for i in range(len(lst)):
            for j in range(i + 1, len(lst)):
                (a, d), (b, c) = sorted([lst[i], lst[j]])
                direct.add((a, b, c, d))
    param = set()
    for t in range(1, H + 1):
        for s in range(1, H + 1):
            for u in range(s, H + 1):
                if (s * u) % t:
                    continue
                a = s * u // t
                quad = (a, a + s, a + u, a + s + u + t)
                if a >= lo and quad[3] <= hi:
                    param.add(quad)
                    # inequality (7)
                    assert H >= t + 2 * math.sqrt(N * t) - 1e-9
    return direct == param and len(direct) == sum(k * (k - 1) // 2 for k in r.values())


def main():
    random.seed(20261127)
    ok = all(lemma4_bijection(N, H) for N, H in
             [(1, 6), (5, 9), (12, 10), (50, 20), (100, 28), (333, 45), (1000, 70)])
    check(ok, "Lemma 4: (t,s,u) <-> pairs a<b<=c<d with ad=bc is a bijection")

    check(all(rho_table(2000)[t] == rho_direct(t) for t in range(1, 2001)),
          "rho(t) = sum_a gcd(a,t) matches the multiplicative formula, t <= 2000")

    cases = [(random.randint(1, 4000), None) for _ in range(400)]
    cases = [(N, random.randint(0, int(5 * math.sqrt(N)) + 6)) for N, _ in cases]
    mism8 = mism = prop5 = prop6 = cor12 = 0
    for N, H in cases:
        b = stats_from_multiplicities(brute_multiplicities(N, H), H)
        p = pair_statistics(N, H)
        if sum(pair_counts_formula8(N, H).values()) != b["C"]:
            mism8 += 1
        if any(b[k] != p[k] for k in ("C", "D", "T", "B2", "B3")):
            mism += 1
        bound = 1 + math.floor((math.sqrt(N + H) - math.sqrt(N)) ** 2 + 1e-12)
        if b["rmax"] > bound:
            prop5 += 1
        if H < 1 + 2 * math.sqrt(N) and b["D"] != 0:
            prop5 += 1
        if H < 2 + 2 * math.sqrt(2 * N) and b["T"] != 0:
            prop5 += 1
        if not (0 <= b["C"] - b["D"] <= b["T"]):
            prop6 += 1
        if not (b["B3"] <= b["T"] and 0 <= b["D"] - b["B2"] <= 2 * b["T"]):
            cor12 += 1
    n = len(cases)
    check(mism8 == 0, f"formula (8) for C(N,H) equals the brute-force count ({n} cases)")
    check(mism == 0, f"pair enumeration gives exact C, D, T, B2, B>=3 ({n} cases)")
    check(prop5 == 0, "Proposition 5: multiplicity bound and both thresholds")
    check(prop6 == 0, "Proposition 6: 0 <= C - D <= T")
    check(cor12 == 0, "Corollary 12: B>=3 <= T and 0 <= D - B2 <= 2T")

    # thresholds are sharp: first H with a repeated product / a triple
    sharp = True
    for N in (10, 37, 101, 1000, 4999):
        H1 = next(H for H in range(0, 400) if pair_statistics(N, H)["D"] > 0)
        sharp &= H1 >= 1 + 2 * math.sqrt(N)
    check(sharp, "first repeated product appears only once H >= 1 + 2 sqrt(N)")


if __name__ == "__main__":
    main()
