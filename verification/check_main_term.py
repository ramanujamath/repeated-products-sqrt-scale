"""Theorems 1, 2 and 7 numerically: D(N,H) and C(N,H) against sqrt(N) G(lambda).

For each N and lambda we put H = floor(lambda sqrt N), compute D, C, T
exactly from the pair parametrization, and print the normalized errors

    (D - sqrt(N) G(lambda)) / N^(1/3),    (C - sqrt(N) G(lambda)) / N^(1/3).

Theorem 1 says the first is O_lambda(log N); in practice it stays bounded.
"""

import math

from common import G, F, check, kappa, pair_statistics, rho_table


def main():
    rho = rho_table(100)
    lams = [1.5, 2.0, 2.5, 2.8, 3.0, 4.0, 5.0, 6.0]
    Ns = [10 ** 6, 10 ** 7, 10 ** 8, 10 ** 9, 10 ** 10]
    print(f"{'lambda':>6} {'N':>12} {'D':>10} {'sqrtN*G':>12} {'T':>6} "
          f"{'(D-RG)/N^1/3':>13} {'(C-RG)/N^1/3':>13}")
    worst = 0.0
    for lam in lams:
        g = G(lam, rho)
        for N in Ns:
            R = math.sqrt(N)
            H = math.floor(lam * R)
            st = pair_statistics(N, H)
            main_term = R * g
            eD = (st["D"] - main_term) / N ** (1 / 3)
            eC = (st["C"] - main_term) / N ** (1 / 3)
            print(f"{lam:6.2f} {N:12d} {st['D']:10d} {main_term:12.1f} {st['T']:6d} "
                  f"{eD:13.4f} {eC:13.4f}")
            if lam <= 2:
                check(st["D"] == 0, f"D = 0 for lambda = {lam} <= 2 (N = {N})")
            if lam <= 2 * math.sqrt(2):
                check(st["T"] == 0 and st["D"] == st["C"],
                      f"T = 0 and D = C for lambda = {lam} <= 2 sqrt 2 (N = {N})")
                check(abs(g - F(lam)) < 1e-12, "G = F on (2, 2 sqrt 2]")
            worst = max(worst, abs(eD) / max(1.0, math.log(2 * N)))
    check(worst < 5, f"max |D - sqrt(N)G| / (N^(1/3) log 2N) = {worst:.3f} stays small")

    # Larger lambda (illustrating Theorems 2 and 3; their hypothesis
    # sqrt(N) >= C1 lambda^12 is far beyond numerical reach).
    big_rho = rho_table(2000)
    k = kappa()
    print()
    print(f"{'lambda':>6} {'N':>12} {'D':>10} {'sqrtN*G':>12} {'T':>7} {'T/N^1/3':>8}"
          f" {'D N/H^3':>9} {'log(l)/pi^2+kappa':>18}")
    worst = 0.0
    for lam in [8.0, 10.0, 12.0]:
        g = G(lam, big_rho)
        for N in [10 ** 8, 4 * 10 ** 8, 9 * 10 ** 8]:
            R = math.isqrt(N)
            H = math.floor(lam * R)
            st = pair_statistics(N, H)
            two_term = math.log(H / R) / math.pi ** 2 + k
            print(f"{lam:6.1f} {N:12d} {st['D']:10d} {R * g:12.1f} {st['T']:7d}"
                  f" {st['T'] / N ** (1 / 3):8.3f} {st['D'] * N / H ** 3:9.5f} {two_term:18.5f}")
            worst = max(worst, abs(st["D"] - R * g) / (R * g))
            check(st["B2"] > 0.99 * (st["B2"] + st["B3"]),
                  f"Corollary 12: almost all repeated products have exactly two representations"
                  f" (lambda = {lam}, N = {N}: {st['B3']} of {st['B2'] + st['B3']} have >= 3)")
    check(worst < 0.01, f"relative error |D - sqrt(N)G|/(sqrt(N)G) <= {worst:.4f} for lambda up to 12")


if __name__ == "__main__":
    main()
