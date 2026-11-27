"""Section 3 checks: the algebra behind the triple bound.

Derivatives are computed exactly (up to rounding) with truncated Taylor
series ("jets"), not with finite differences.  Checked:

  (13)  (S-h)^2 - 4ad = (s+u+t-h)^2 - 4h su/t        (exact integers)
  discriminant  = R^2 g^2 + 2 R J + (z+v)^2          (Section 3.2)
  P(x) = x^2 g(x)^2
  (16)  A' = -8hv/(t g^3),  w - A = -x A' = 8hvx/(t g^3)
  (21)  w' = -24 h v x^3 (x^2-t)(x^2+t) / (t P^(5/2))
        B' = (t/2) A' W'
  (32)  f'' (w - A) = 16 h v / (x^2 g^3)
  Lemma 9: Phi'' = 2 alpha/x^3 + (beta H_P P + x^3 N_Q)/(x^3 P^(5/2))
  Section 3.4: kA + B = Q/sqrt(P) with Q = (k(1-2h/t)+v) x^2 + t(k+v)
  bounds (15), (17), (29) on sampled grids of I_t
"""

import math
import random
from fractions import Fraction

import numpy as np

from common import check

ORDER = 4


class Jet:
    """Truncated Taylor series c0 + c1 e + ... + cK e^K at a point."""

    def __init__(self, c):
        self.c = np.asarray(c, dtype=float)

    @staticmethod
    def var(x0):
        c = np.zeros(ORDER + 1)
        c[0], c[1] = x0, 1.0
        return Jet(c)

    @staticmethod
    def const(a):
        c = np.zeros(ORDER + 1)
        c[0] = a
        return Jet(c)

    def _lift(self, o):
        return o if isinstance(o, Jet) else Jet.const(o)

    def __add__(self, o):
        return Jet(self.c + self._lift(o).c)

    __radd__ = __add__

    def __sub__(self, o):
        return Jet(self.c - self._lift(o).c)

    def __rsub__(self, o):
        return Jet(self._lift(o).c - self.c)

    def __neg__(self):
        return Jet(-self.c)

    def __mul__(self, o):
        o = self._lift(o)
        return Jet(np.convolve(self.c, o.c)[:ORDER + 1])

    __rmul__ = __mul__

    def recip(self):
        c = self.c
        r = np.zeros(ORDER + 1)
        r[0] = 1 / c[0]
        for n in range(1, ORDER + 1):
            r[n] = -sum(c[k] * r[n - k] for k in range(1, n + 1)) / c[0]
        return Jet(r)

    def __truediv__(self, o):
        return self * self._lift(o).recip()

    def __rtruediv__(self, o):
        return self._lift(o) * self.recip()

    def sqrt(self):
        c = self.c
        r = np.zeros(ORDER + 1)
        r[0] = math.sqrt(c[0])
        for n in range(1, ORDER + 1):
            r[n] = (c[n] - sum(r[k] * r[n - k] for k in range(1, n))) / (2 * r[0])
        return Jet(r)

    def __pow__(self, k):
        out = Jet.const(1.0)
        for _ in range(k):
            out = out * self
        return out

    def d(self, k):
        return self.c[k] * math.factorial(k)


def close(a, b, tol=1e-9):
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


def functions(x, t, h):
    v = t - h
    f = t / x
    W = x + t / x
    g = (W * W - 4 * h).sqrt()
    A = (W - 2 * h * x / t) / g
    B = v * W / g
    P = x ** 4 + (2 * t - 4 * h) * x ** 2 + t * t
    return v, f, W, g, A, B, P


def main():
    random.seed(7)

    # (13) and the discriminant expansion, exact integers
    ok13 = okJ = True
    for _ in range(20000):
        t = random.randint(2, 60)
        h = random.randint(1, t - 1)
        s = random.randint(1, 500)
        u = random.randint(s, 900)
        a = Fraction(s * u, t)
        d = a + s + u + t
        S = a + d
        lhs = (S - h) ** 2 - 4 * a * d
        rhs = (s + u + t - h) ** 2 - Fraction(4 * h * s * u, t)
        ok13 &= lhs == rhs
        rhs = float(rhs)
        # Section 3.2, with R arbitrary, x = s/R, z = u - R t/x
        R = random.uniform(5, 100)
        x = s / R
        v = t - h
        W = x + t / x
        g2 = W * W - 4 * h
        z = u - R * t / x
        J = (W - 2 * h * x / t) * z + v * W
        scale = (R * W + abs(z) + v) ** 2
        okJ &= abs(rhs - (R * R * g2 + 2 * R * J + (z + v) ** 2)) <= 1e-9 * scale
    check(ok13, "(13): (S-h)^2 - 4ad = (s+u+t-h)^2 - 4h su/t")
    check(okJ, "Section 3.2: discriminant = R^2 g^2 + 2RJ + (z+v)^2")

    flags = dict(P=True, A1=True, d=True, w1=True, B1=True, fd=True, Q=True, Phi=True)
    for _ in range(3000):
        t = random.randint(2, 400)
        h = random.randint(1, t - 1)
        x0 = random.uniform(0.05, 3 * math.sqrt(t))
        x = Jet.var(x0)
        v, f, W, g, A, B, P = functions(x, t, h)
        flags["P"] &= close(P.d(0), (x * x * g * g).d(0))
        A1 = A.d(1)
        flags["A1"] &= close(A1, -8 * h * v / (t * g.d(0) ** 3))
        w = Jet(np.array([g.d(2 + k) / math.factorial(k) for k in range(ORDER - 1)] + [0, 0]))
        fpp = Jet(np.array([f.d(2 + k) / math.factorial(k) for k in range(ORDER - 1)] + [0, 0]))
        wj = w / fpp  # jet of w = g''/f'' (valid to order ORDER-2)
        dval = wj.d(0) - A.d(0)
        flags["d"] &= close(dval, -x0 * A1) and close(dval, 8 * h * v * x0 / (t * g.d(0) ** 3))
        w1_formula = (-24 * h * v * x0 ** 3 * (x0 ** 2 - t) * (x0 ** 2 + t)
                      / (t * P.d(0) ** 2.5))
        flags["w1"] &= close(wj.d(1), w1_formula, 1e-7)
        flags["B1"] &= close(B.d(1), t / 2 * A1 * W.d(1), 1e-7)
        flags["fd"] &= close(fpp.d(0) * dval, 16 * h * v / (x0 ** 2 * g.d(0) ** 3))
        k = random.randint(-5, 50)
        Qx = (k * (1 - 2 * h / t) + v) * x0 ** 2 + t * (k + v)
        flags["Q"] &= close((k * A + B).d(0), Qx / math.sqrt(P.d(0)))

        # Lemma 9: second derivative of Phi = alpha/x + beta sqrt(P)/x + Q/sqrt(P)
        alpha, beta = random.uniform(-5, 5), random.uniform(-5, 5)
        q2, q1, q0 = (random.uniform(-5, 5) for _ in range(3))
        Q = q2 * x * x + q1 * x + q0
        Phi = alpha / x + beta * P.sqrt() / x + Q / P.sqrt()
        p0, p1, p2 = P.d(0), P.d(1), P.d(2)
        Qv, Q1, Q2 = Q.d(0), Q.d(1), Q.d(2)
        HP = 2 * p0 ** 2 - x0 * p0 * p1 + 0.5 * x0 ** 2 * p0 * p2 - 0.25 * x0 ** 2 * p1 ** 2
        NQ = Q2 * p0 ** 2 - Q1 * p0 * p1 - 0.5 * Qv * p0 * p2 + 0.75 * Qv * p1 ** 2
        formula = 2 * alpha / x0 ** 3 + (beta * HP * p0 + x0 ** 3 * NQ) / (x0 ** 3 * p0 ** 2.5)
        flags["Phi"] &= close(Phi.d(2), formula, 1e-8)

    check(flags["P"], "P(x) = x^4 + (2t-4h)x^2 + t^2 = x^2 g(x)^2")
    check(flags["A1"], "(16): A' = -8hv/(t g^3)")
    check(flags["d"], "(16): d = w - A = -x A' = 8hvx/(t g^3), with w = g''/f''")
    check(flags["w1"], "(21): w' = -24hv x^3 (x^2-t)(x^2+t)/(t P^(5/2))")
    check(flags["B1"], "Section 3.3: B' = (t/2) A' W'")
    check(flags["fd"], "(32): f'' d = 16hv/(x^2 g^3)")
    check(flags["Q"], "Section 3.4: kA + B = Q/sqrt(P), Q = (k(1-2h/t)+v)x^2 + t(k+v)")
    check(flags["Phi"], "Lemma 9: formula for Phi'' with H_P and N_Q")

    # degrees in Lemma 9: H_P and N_Q have degree <= 8
    rng = np.random.default_rng(3)
    deg_ok = True
    for _ in range(200):
        t = int(rng.integers(2, 50))
        h = int(rng.integers(1, t))
        P = np.polynomial.Polynomial([t * t, 0, 2 * t - 4 * h, 0, 1])
        Q = np.polynomial.Polynomial(rng.normal(size=3))
        X = np.polynomial.Polynomial([0, 1])
        HP = 2 * P ** 2 - X * P * P.deriv() + 0.5 * X ** 2 * P * P.deriv(2) - 0.25 * X ** 2 * P.deriv() ** 2
        NQ = Q.deriv(2) * P ** 2 - Q.deriv() * P * P.deriv() - 0.5 * Q * P * P.deriv(2) + 0.75 * Q * P.deriv() ** 2
        deg_ok &= HP.trim(1e-9).degree() <= 8 and NQ.trim(1e-9).degree() <= 8
        second = (HP * P + X ** 3 * NQ)
        deg_ok &= second.trim(1e-9).degree() <= 12
    check(deg_ok, "Lemma 9: deg H_P, deg N_Q <= 8 and deg(beta H_P P + x^3 N_Q) <= 12 < 13,"
                  " so the degree-26 polynomial (27) has leading term y^2 x^26")

    # bounds on I_t = [t/(2 lambda), 2 sqrt t]
    bounds_ok = True
    for lam in [3.0, 5.0, 12.0, 40.0]:
        for t in range(2, int(lam * lam / 4) + 1):
            if t >= lam * lam / 4:
                continue
            xs = np.linspace(t / (2 * lam), 2 * math.sqrt(t), 400)
            for h in sorted({1, t // 2 or 1, t - 1}):
                v = t - h
                W = xs + t / xs
                g = np.sqrt(W * W - 4 * h)
                A = (W - 2 * h * xs / t) / g
                d = 8 * h * v * xs / (t * g ** 3)
                fpp = 2 * t / xs ** 3
                bounds_ok &= np.all(g >= 2 * math.sqrt(v) - 1e-12) and np.all(W <= 3 * lam)
                bounds_ok &= np.all(fpp >= 1 / (4 * math.sqrt(t)) - 1e-12) and np.all(fpp <= 16 * lam ** 3 / t ** 2 + 1e-9)
                bounds_ok &= np.all(np.abs(A) <= 1) and np.all(d <= lam) and np.all(d >= 4 * h * v / (27 * lam ** 4))
                bounds_ok &= np.all(d <= 2 * h / math.sqrt(t * v) + 1e-12)
                fd = fpp * d
                bounds_ok &= np.all(fd >= 2 / (27 * lam ** 3)) and np.all(fd <= 8 * lam ** 2 / t + 1e-9)
    check(bounds_ok, "bounds (15), (17), (29), (32) hold on sampled grids of I_t")


if __name__ == "__main__":
    main()
