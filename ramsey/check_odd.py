"""Finite arithmetic for odd-degree.md, equation (1). Uses no floating point."""
from fractions import Fraction as Q
from math import ceil, floor, isqrt


def root(n):
    scale = 10**14
    a = isqrt(n * scale**2)
    return Q(a, scale), Q(a + 1, scale)


def interval(m, tmin=0, tmax=None):
    """Outward enclosure for s after dividing (1) by sqrt(m)."""
    n = m*m + m + 4
    k = m + 1
    r0, r1 = root(m)
    d0, d1 = root(m - 3)
    if tmax is None:
        tmax = n // 4
        if isqrt(m - 3)**2 != m - 3:
            tmax = min(tmax, k)
    assert 0 <= tmin <= tmax
    high = k/d0 - (Q(n, 2*m) + Q(3*tmin, m*m))/r1
    err = (Q(n, 2*m) + Q(3*tmax, m*m) + Q(15*n, 4*m**3)
           + Q(35*81*n, 128*m**3*(m-3)))
    low = k/d1 - err/r0
    return low, high


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are enabled.")
    survivors = []
    for m in range(6, 1000, 2):
        low, high = interval(m)
        assert low <= high
        for s in range(ceil(low), floor(high) + 1):
            if s % 2:
                survivors.append((m, s))
    print("Odd candidates (m, s):", survivors)
    assert survivors == [(28, 3), (92, 5), (188, 7)]
    assert [(m, s) for m, s in survivors if (m*m + m + 4)*m % 6 == 0] == [(28, 3)]

    n = 28**2 + 28 + 4
    assert interval(28, tmax=18)[0] > 3
    assert interval(28, tmin=64)[1] < 3
    assert all(b*(450-b) > 34*n for b in range(4*19, 4*63 + 1))
    print("Passed for every even m in [6, 998].")

