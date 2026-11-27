"""Section 4 and Section 5.3 checks: F, G, kappa, Theorem 11.

  * the integral formula  int_alpha^1 (z/x - 1 - 1/x^2) dx = F(z)
  * F'(z) = arcosh(z/2) and F(2+e) = (2/3) e^(3/2) + O(e^(5/2))
  * the two Beta-type integrals used in the proof of Theorem 11
  * a(n) = rho(n)/n = sum_{k|n} mu(k) tau(n/k)/k
  * sum_{n<=x} a(n) = x log x / zeta(2) + b0 x + O(sqrt x)
  * G(lambda) = lambda^3 log(lambda)/pi^2 + kappa lambda^3 + O(lambda^2)
"""

import math

import numpy as np
from scipy import integrate

from common import EULER_GAMMA, ZETA2, F, G, check, kappa, rho_table, zeta_prime_2


def mobius_table(n):
    mu = np.ones(n + 1, dtype=np.int64)
    is_p = np.ones(n + 1, dtype=bool)
    is_p[:2] = False
    for p in range(2, n + 1):
        if is_p[p]:
            is_p[2 * p::p] = False
            mu[p::p] *= -1
            mu[p * p::p * p] = 0
    return mu


def tau_table(n):
    tau = np.zeros(n + 1, dtype=np.int64)
    for d in range(1, n + 1):
        tau[d::d] += 1
    return tau


def main():
    # F as an integral (end of the proof of Theorem 7)
    worst = 0.0
    for z in [2.001, 2.1, 2.5, 3, 4, 7, 15, 40]:
        alpha = (z - math.sqrt(z * z - 4)) / 2
        val, _ = integrate.quad(lambda x: z / x - 1 - 1 / x ** 2, alpha, 1,
                                epsabs=1e-13, epsrel=1e-13)
        worst = max(worst, abs(val - F(z)))
        assert 1 / z <= alpha + 1e-15
    check(worst < 1e-10, f"int_alpha^1 (z/x-1-1/x^2) dx = F(z)  (max error {worst:.1e})")

    # F' = arcosh(z/2) and the threshold expansion
    worst = 0.0
    for z in [2.01, 2.3, 3.7, 9.0]:
        h = 1e-6
        der = (F(z + h) - F(z - h)) / (2 * h)
        worst = max(worst, abs(der - math.acosh(z / 2)))
    check(worst < 1e-7, "F'(z) = arcosh(z/2)")
    ratios = [(F(2 + e) - (2 / 3) * e ** 1.5) / e ** 2.5 for e in [1e-1, 1e-2, 1e-3, 1e-4]]
    check(all(abs(r + 1 / 60) < 2e-3 for r in ratios[1:]),
          f"F(2+e) = (2/3)e^(3/2) - (1/60)e^(5/2) + ...  (ratios {['%.5f' % r for r in ratios]})")

    # Beta integrals
    i1, _ = integrate.quad(lambda y: math.sqrt(1 - y), 0, 1)
    i2, _ = integrate.quad(lambda y: math.log(y) * math.sqrt(1 - y), 0, 1, limit=200)
    check(abs(i1 - 2 / 3) < 1e-12 and abs(i2 - (4 / 3 * math.log(2) - 16 / 9)) < 1e-10,
          "int sqrt(1-y) = 2/3 and int log(y) sqrt(1-y) = (4/3)log 2 - 16/9")

    # constants
    zp = zeta_prime_2()
    check(abs(zp - (-0.93754825431584375370)) < 1e-12, f"zeta'(2) = {zp:.15f}")
    k = kappa()
    a0 = 1 / ZETA2
    b0 = (2 * EULER_GAMMA - 1) / ZETA2 - zp / ZETA2 ** 2
    check(abs((b0 / 12 - 2 * a0 / 9) - k) < 1e-15 and abs(a0 / 6 - 1 / math.pi ** 2) < 1e-15,
          f"kappa = b0/12 - 2 a0/9 = {k:.12f}, a0/6 = 1/pi^2")

    # a(n) identity and the summatory estimate (42)
    n = 200_000
    rho = rho_table(n)
    mu = mobius_table(n)
    tau = tau_table(n)
    a_direct = np.zeros(n + 1)
    for kk in range(1, n + 1):
        if mu[kk]:
            a_direct[kk::kk] += mu[kk] / kk * tau[1:n // kk + 1]
    idx = np.arange(1, n + 1)
    check(np.allclose(rho[1:] / idx, a_direct[1:], rtol=0, atol=1e-9),
          f"rho(n)/n = sum_(k|n) mu(k) tau(n/k)/k for n <= {n}")
    A = np.cumsum(rho[1:] / idx)
    x = idx.astype(float)
    err = (A - a0 * x * np.log(x) - b0 * x) / np.sqrt(x)
    check(np.max(np.abs(err[100:])) < 3,
          f"(A(x) - a0 x log x - b0 x)/sqrt(x) bounded: max {np.max(np.abs(err[100:])):.3f}")

    # Theorem 11
    big = rho_table(1_000_000)
    print(f"{'lambda':>8} {'G':>16} {'(G - main)/lambda^2':>22}")
    vals = []
    for lam in [10, 20, 50, 100, 200, 500, 1000, 1999]:
        g = G(lam, big)
        main_part = lam ** 3 * math.log(lam) / math.pi ** 2 + k * lam ** 3
        e = (g - main_part) / lam ** 2
        vals.append(e)
        print(f"{lam:8d} {g:16.3f} {e:22.5f}")
    check(max(abs(v) for v in vals) < 3,
          "Theorem 11: (G(lambda) - lambda^3 log(lambda)/pi^2 - kappa lambda^3)/lambda^2 stays bounded")

    # positivity of G and monotone behaviour near threshold
    check(all(G(l) > 0 for l in np.linspace(2.0001, 30, 200)) and G(2.0) == 0,
          "G(lambda) = 0 at lambda = 2 and G(lambda) > 0 for lambda > 2")


if __name__ == "__main__":
    main()
