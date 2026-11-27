"""Section 3.5: the truncated Fourier expansion (28) of e(-a{theta}).

For real a with |a| <= P0/2 the claim is

    e(-a{theta}) = sum_{|p|<=P0} c_p(a) e(p theta) + O(E_P0(theta)),
    E_P0(theta) = min(1, 1/(P0 ||theta||))   (and 1 at integers),

with an absolute implied constant.  We sample a, theta (including theta
very close to and equal to integers) and report the largest ratio
|error| / E_P0(theta).
"""

import math

import numpy as np

from common import check


def e(x):
    return np.exp(2j * np.pi * x)


def c(p, a):
    """c_p(a) = int_0^1 e(-(p+a)u) du for an integer array p and a real a."""
    s = p + a
    out = np.ones_like(s, dtype=complex)
    nz = s != 0
    out[nz] = (1 - e(-a)) / (2j * np.pi * s[nz])
    return out


def worst_ratio(P0, n_a=40, n_theta=4000, rng=None):
    rng = rng or np.random.default_rng(0)
    p = np.arange(-P0, P0 + 1)
    worst = 0.0
    a_vals = np.concatenate([rng.uniform(-P0 / 2, P0 / 2, n_a), [0.0, P0 / 2, -P0 / 2, 0.5, 1.0]])
    near = np.concatenate([10.0 ** -np.arange(1, 12), [0.0]])
    thetas = np.concatenate([rng.uniform(-3, 3, n_theta), 2 + near, 2 - near, near, -near])
    for a in a_vals:
        coeff = c(p.astype(float), a)
        frac = thetas - np.floor(thetas)
        exact = e(-a * frac)
        approx = (coeff[None, :] * e(np.outer(thetas, p))).sum(axis=1)
        dist = np.abs(thetas - np.round(thetas))
        E = np.where(dist == 0, 1.0, np.minimum(1.0, 1.0 / (P0 * np.where(dist == 0, 1, dist))))
        worst = max(worst, float(np.max(np.abs(exact - approx) / E)))
    return worst


def main():
    rng = np.random.default_rng(2026)
    results = {P0: worst_ratio(P0, rng=rng) for P0 in [4, 16, 64, 256, 1024]}
    for P0, w in results.items():
        print(f"P0 = {P0:5d}: max |error| / E_P0 = {w:.3f}")
    check(max(results.values()) < 3,
          "(28): error / E_P0(theta) is uniformly bounded (by < 3) in a, theta and P0")


if __name__ == "__main__":
    main()
