"""Shared routines for the verification scripts.

Notation follows the paper.  For integers N >= 1 and H >= 0, the interval is
I = {N, N+1, ..., N+H}, and r(m) is the number of unordered pairs {a, b}
(squares allowed) with a, b in I and ab = m.

    M(N,H) = number of distinct products ab,        a, b in I
    D(N,H) = binom(H+2, 2) - M(N,H)                 (the deficit)
    C(N,H) = sum_m binom(r(m), 2)                   (pairs of representations)
    T(N,H) = sum_m binom(r(m), 3)                   (triples of representations)

Only numpy and the standard library are used.
"""

from __future__ import annotations

import math
from collections import Counter, defaultdict

import numpy as np

# ---------------------------------------------------------------------------
# Brute force (small parameters only)
# ---------------------------------------------------------------------------


def brute_multiplicities(N: int, H: int) -> Counter:
    """Return the Counter m -> r(m) by listing every unordered pair."""
    r = Counter()
    for a in range(N, N + H + 1):
        for b in range(a, N + H + 1):
            r[a * b] += 1
    return r


def stats_from_multiplicities(r: Counter, H: int) -> dict:
    M = len(r)
    D = (H + 2) * (H + 1) // 2 - M
    C = sum(k * (k - 1) // 2 for k in r.values())
    T = sum(k * (k - 1) * (k - 2) // 6 for k in r.values())
    B2 = sum(1 for k in r.values() if k == 2)
    B3 = sum(1 for k in r.values() if k >= 3)
    rmax = max(r.values()) if r else 0
    return dict(M=M, D=D, C=C, T=T, B2=B2, B3=B3, rmax=rmax)


# ---------------------------------------------------------------------------
# Pair parametrization (Lemma 4) -- exact and fast
# ---------------------------------------------------------------------------


def t_range(N: int, H: int) -> range:
    """Values of t allowed by inequality (7): H >= t + 2 sqrt(N t)."""
    tmax = 0
    t = 1
    while H >= t and (H - t) ** 2 >= 4 * N * t:
        tmax = t
        t += 1
    return range(1, tmax + 1)


def _gcd_vec(a: np.ndarray, t: int) -> np.ndarray:
    return np.gcd(a, np.int64(t))


def pair_counts_formula8(N: int, H: int) -> dict:
    """C_t(N,H) for each t, computed from the closed formula (8)."""
    out = {}
    for t in t_range(N, H):
        smax = (H - t) // 2
        s = np.arange(1, smax + 1, dtype=np.int64)
        q = t // _gcd_vec(s, t)
        L = np.maximum(s, -((-t * N) // s))  # ceil(tN/s)
        U = (t * (N + H)) // (s + t) - t
        c = U // q - (L - 1) // q
        out[t] = int(np.maximum(c, 0).sum())
    return out


def enumerate_pairs(N: int, H: int):
    """Yield numpy arrays (t, s, u) of all pairs of representations.

    Every unordered pair of distinct representations of one product
    corresponds to exactly one triple (t, s, u) of Lemma 4.
    """
    for t in t_range(N, H):
        smax = (H - t) // 2
        s = np.arange(1, smax + 1, dtype=np.int64)
        q = t // _gcd_vec(s, t)
        L = np.maximum(s, -((-t * N) // s))
        U = (t * (N + H)) // (s + t) - t
        first = ((L - 1) // q + 1) * q
        cnt = np.maximum(U // q - (L - 1) // q, 0)
        keep = cnt > 0
        if not keep.any():
            continue
        s, q, first, cnt = s[keep], q[keep], first[keep], cnt[keep]
        total = int(cnt.sum())
        idx = np.repeat(np.arange(len(s)), cnt)
        offs = np.arange(total) - np.repeat(np.cumsum(cnt) - cnt, cnt)
        uu = first[idx] + q[idx] * offs
        ss = s[idx]
        yield np.full(total, t, dtype=np.int64), ss, uu


_P1, _P2 = 2147483647, 2147483629  # two primes below 2^31


def pair_statistics(N: int, H: int) -> dict:
    """Exact D, C, T, B2, B>=3 from the pair parametrization.

    Pairs are grouped by product.  A product with r representations occurs
    in binom(r,2) pairs.  Grouping uses a hash of m modulo two primes; equal
    products always share a hash, and every group with more than one pair is
    re-checked with exact Python integers, so the result is exact.
    """
    keys = []
    quads = []
    for t, s, u in enumerate_pairs(N, H):
        a = s * u // t
        d = a + s + u + t
        assert np.all(a * t == s * u)
        h = ((a % _P1) * (d % _P1) % _P1) * _P2 + ((a % _P2) * (d % _P2) % _P2)
        keys.append(h)
        quads.append(np.stack([a, s, u, t], axis=1))
    if not keys:
        return dict(C=0, D=0, T=0, B2=0, B3=0, rmax=1 if H >= 0 else 0)
    keys = np.concatenate(keys)
    quads = np.concatenate(quads)
    C = len(keys)
    order = np.argsort(keys, kind="stable")
    ks = keys[order]
    boundaries = np.flatnonzero(np.diff(ks)) + 1
    starts = np.concatenate([[0], boundaries])
    sizes = np.diff(np.concatenate([starts, [len(ks)]]))
    pairs_per_product = Counter()
    pairs_per_product[1] = int((sizes == 1).sum())
    for st, sz in zip(starts[sizes > 1], sizes[sizes > 1]):
        exact = Counter()
        for row in quads[order[st:st + sz]]:
            a, s_, u_, t_ = (int(x) for x in row)
            exact[a * (a + s_ + u_ + t_)] += 1
        for v in exact.values():
            pairs_per_product[v] += 1
    D = T = B2 = B3 = 0
    rmax = 1
    for npairs, howmany in pairs_per_product.items():
        r = (1 + math.isqrt(1 + 8 * npairs)) // 2
        assert r * (r - 1) // 2 == npairs, "pair count is not triangular"
        D += (r - 1) * howmany
        T += r * (r - 1) * (r - 2) // 6 * howmany
        if r == 2:
            B2 += howmany
        else:
            B3 += howmany
        rmax = max(rmax, r)
    return dict(C=C, D=D, T=T, B2=B2, B3=B3, rmax=rmax)


# ---------------------------------------------------------------------------
# The coefficient G(lambda)
# ---------------------------------------------------------------------------


def F(z: float) -> float:
    if z <= 2:
        return 0.0
    r = math.sqrt(z * z - 4)
    return z * math.log((z + r) / 2) - r


def rho_table(n: int) -> np.ndarray:
    """rho(t) = #{(a,b) mod t : t | ab} for 0 <= t <= n (rho(0) unused).

    rho is multiplicative with rho(p^k) = (k+1) p^k - k p^(k-1).
    """
    rho = np.ones(n + 1, dtype=np.int64)
    spf = np.zeros(n + 1, dtype=np.int64)
    for p in range(2, n + 1):
        if spf[p] == 0:
            spf[p::p] = np.where(spf[p::p] == 0, p, spf[p::p])
    for m in range(2, n + 1):
        p = spf[m]
        k, mm = 0, m
        while mm % p == 0:
            mm //= p
            k += 1
        pk = p ** k
        rho[m] = rho[mm] * ((k + 1) * pk - k * (pk // p))
    return rho


def rho_direct(t: int) -> int:
    return sum(math.gcd(a, t) for a in range(t))


def G(lam: float, rho: np.ndarray | None = None) -> float:
    X = lam * lam / 4
    tmax = math.ceil(X) - 1
    if tmax < 1:
        return 0.0
    if rho is None or len(rho) <= tmax:
        rho = rho_table(tmax)
    t = np.arange(1, tmax + 1, dtype=np.float64)
    z = lam / np.sqrt(t)
    ok = z > 2
    z = z[ok]
    r = np.sqrt(z * z - 4)
    Fz = z * np.log((z + r) / 2) - r
    return float(np.sum(rho[1:tmax + 1][ok] / np.sqrt(t[ok]) * Fz))


# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

EULER_GAMMA = 0.57721566490153286060651209
ZETA2 = math.pi ** 2 / 6


def zeta_prime_2(n_terms: int = 10_000) -> float:
    """zeta'(2) = -sum log(n)/n^2 via Euler-Maclaurin after n_terms terms."""
    n = np.arange(1, n_terms, dtype=np.float64)
    head = -np.sum(np.log(n) / n ** 2)
    x = float(n_terms)
    # tail  -sum_{k>=x} log k / k^2  with Euler-Maclaurin
    f = math.log(x) / x ** 2
    integral = (math.log(x) + 1) / x
    f1 = (1 - 2 * math.log(x)) / x ** 3
    f3 = (26 - 24 * math.log(x)) / x ** 5  # third derivative of log x / x^2
    tail = integral + f / 2 - f1 / 12 + f3 / 720
    return head - tail


def kappa() -> float:
    zp = zeta_prime_2()
    return (6 * EULER_GAMMA - 11) / (36 * ZETA2) - zp / (12 * ZETA2 ** 2)


def check(cond: bool, msg: str) -> None:
    status = "PASS" if cond else "FAIL"
    print(f"[{status}] {msg}")
    if not cond:
        raise SystemExit(1)
