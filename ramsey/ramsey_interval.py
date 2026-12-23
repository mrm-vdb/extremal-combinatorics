"""Integer interval certificates for f(m*m+z) <= m*m+z + m+1.
Only Python's standard library. Bounds are rounded outwards at every step.
"""
import argparse
from math import isqrt
from fractions import Fraction as Q


def root(d, precision=10**14):
    a = isqrt(d * precision**2)
    return Q(a, precision), Q(a + 1, precision)


def zero_clique_bound(k,n,bmax):
    """Bound 4*m*b+3*sum e_x, using cross mixing from cliques to zeroes."""
    m = k-1
    best = 0
    for u in range(n+1):
        gap = (k-6)*n-k*u
        c = n-u
        if gap > 0:
            h = (m+3)*u*(n-u)
            c = min(c, n*h//(h+gap**2))
        best = max(best, 4*m*min(bmax,u) + 3*(2*(n-u)+c))
    return best


def bounds(m, z):
    assert (z == 3 and m % 2 == 1) or (z == 5 and m % 2 == 0)
    assert m > z
    k = m + 1
    n = k*m + 1 + z
    a = (z - 3)//2
    h = a + 2
    rl, rh = root(m)
    dl, dh = root(m-z)
    _, rhop = root(m+z)
    # Mixing bound for the set of vertices with h incident triangle-free edges.
    b = int(n*(h+rhop)/(k+rhop))
    if z == 3:
        # Cauchy on the number of B-neighbors at vertices outside B.
        p = 2*k+7
        b = min(b,(p+isqrt(p*p+4*n*(k-7)))//2)
    # Triangle incidences sum to a multiple of 3.
    b0 = (n*((k-a)//2)) % 3
    b -= (b-b0) % 3
    assert b >= b0
    # T_2 counts directed edges within each far-neighbor set.
    # Up to six on 3 vertices and eight on 4 in a C4-free graph.
    t_lo, t_hi = (6, 0) if z == 3 else (8, 2)
    # For b bigger the lower bound is weaker, as m >= 5.
    t2 = (n-b)*t_lo + b*t_hi
    if z == 3:
        # A vertex with two or more edges inside D(x) has <=12 such neighbors.
        heavy = int(n*(12+rhop)/(k+rhop))
        t2 = min(t2, 2*(n-b)+4*heavy)
    # Separate backtracking walks of length 3, then bound j>=4 geometrically.
    t3 = (2*z-1)*(a*n+2*b) + z*(z-1)**2*n
    tail = Q(5*t3,16*m**3) + Q(35*n*z**4,128*m**3*(m-z))
    first_two = Q(a*n+2*b,2*m) + Q(3*t2,8*m*m)
    if z == 3 and k <= 64:
        first_two = min(first_two, Q(zero_clique_bound(k,n,b),4*m*m))
    low = k/dh - (first_two + tail)/rl
    high = k/dl - Q(a*n+2*b0,2*m)/rh
    return low, high, b0, b


def odd_intersection(lower, upper):
    first = -((-lower)//1)
    first += (first + 1) % 2
    return first <= upper


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--max',type=int,default=2000)
    parser.add_argument('--show',type=int,nargs='*',default=[])
    args = parser.parse_args()
    for z in [3,5]:
        tested, certified = 0, []
        for m in range(z+2 if z == 3 else z+1, args.max+1, 2):
            lo,hi,b0,b = bounds(m,z)
            tested += 1
            if not odd_intersection(lo,hi):
                certified.append(m)
            if m in args.show:
                print(f'z={z}, m={m}, b in [{b0},{b}] step 3, s in [{float(lo):.8f},{float(hi):.8f}] (rounded for display)')
        print(f'z={z}, certified {len(certified)} of {tested}, first m values: {certified[:12]}')



