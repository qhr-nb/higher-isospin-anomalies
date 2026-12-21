"""Exact checks for the higher-isospin anomaly and mass formulas. Python >=3.9."""
from collections import Counter
from fractions import Fraction as F
from math import isqrt


def divisors(n):
    result = set()
    for d in range(1, isqrt(n) + 1):
        if n % d == 0:
            result.update((d, n // d))
    return result


def integer_cube_root(n):
    lo, hi = 0, 1
    while hi**3 < n:
        hi *= 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid**3 < n:
            lo = mid
        else:
            hi = mid
    if hi**3 == n:
        return hi
    return None


def exceptional_points(q):
    """Find k for which the residual singlet count is below q+1."""
    for k in range(1, q):
        u = integer_cube_root(q * k * (k*k + q*q - 1))
        if u is not None:
            yield F(k), F(u, k)
    # For 0 < k < 1 only E-L pairing is possible. Use the rational root theorem.
    for h in range(q - 3, 0, -2):
        for b in divisors(q - 1):
            for a in divisors(h**3):
                if a >= b:
                    continue
                k = F(a, b)
                if k.denominator != b:
                    continue
                if (k + h)**3 == q * k * (k*k + q*q - 1):
                    yield k, (k + h) / k


def mismatch(charges):
    """Hypercharges needed in units of d. Input is in EM charge units."""
    counts = Counter(charges)
    return [-x for x in counts if x for _ in range(counts[x] - counts[-x])]


def minimum(q, k, c):
    if k == 1:
        return 0
    if k.denominator == 1 and k < q:
        return int(k) + 1
    twice_m = k * (1 - c)
    matches = twice_m in range(1 - q, q, 2)
    return q + 1 - 2 * int(matches)


def verify(n, q, k, c):
    """Normalize A=1 and evaluate the anomalies from the original multiplets."""
    assert c**3 == q + F(q * (q*q - 1), k*k)
    weights = [F(i, 2) for i in range(1 - q, q, 2)]
    d = 2 * n / k
    w = [-1 - d*m for m in weights]
    lepton, e = -n, n*c
    grav = n*q + n*sum(w) + q*lepton + e
    cubic = n*q + n*sum(x**3 for x in w) + q*lepton**3 + e**3
    assert q + sum(w) == n + lepton == cubic == 0
    assert grav == n*(c - q)
    assert all(m + 1/d + x/d == 0 for m, x in zip(weights, w))
    spectrum = [m + lepton/d for m in weights] + [e/d]
    extra = mismatch(spectrum)
    assert len(extra) == minimum(q, k, c)
    assert not mismatch(spectrum + extra)
    assert sum(d*x for x in extra) == -grav
    assert sum((d*x)**3 for x in extra) == 0
    if grav:
        assert len(extra) >= 4
        repair = [(-grav / 6)*z for z in (-1, -12, 9, 10)]
        assert sum(repair) == -grav and sum(z**3 for z in repair) == 0
    return sorted(extra)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable assertions.")
    for q in range(3, 101):
        # The tangent at (c,t)=(q,1), reflected to t>0.
        c = F(q*(q*q + 8), 4*(q*q - 1))
        t = abs(1 - F(3*q, 2*(q*q - 1))*(q - c))
        assert 0 < t < 1 and c != q
        for n in (3, 5, 9):
            verify(n, q, 1/t, c)
            verify(n, q, F(1), F(q))
    print("Tangent and anomaly-free points verified for 3 <= q <= 100.")
    print("Exceptional rational points for 3 <= q <= 50, excluding k=1")
    print("q,k,c,minimum")
    for q in range(3, 51):
        for k, c in exceptional_points(q):
            verify(3, q, k, c)
            if k != 1:
                print(q, k, c, minimum(q, k, c), sep=",")
    assert verify(3, 3, F(8), F(3, 2)) == [-6, 3, 4, 5]
    assert verify(3, 8, F(3), F(4)) == [-6, 3, 4, 5]
    assert verify(3, 3, F(1), F(3)) == []
    assert mismatch([-5, -4, -3, 6, -1, -12, 9, 10])
    print("All checks passed.")


if __name__ == "__main__":
    main()
