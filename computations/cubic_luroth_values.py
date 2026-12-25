"""Recover eight triples among twenty-four critical values by rank on nine points."""
from collections import Counter
from functools import cache
from itertools import permutations, product
from math import factorial, prod
from pathlib import Path
import sys

from flint import fq_default_ctx, fmpz_mod_poly_ctx, nmod_poly

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cubic_luroth_k3 import F
from cubic_luroth import Q, determinant, smooth

PRIMES = (17, 59, 89, 2741)
DOUBLE = (2, 1, 0, 0, 0, 1, -2, 3, -3)
COLUMNS = [a for a in product(range(4), repeat=3) if 1 <= sum(a) <= 3]
GENUINE = ((0, 0, 3), (0, 3, 0), (3, 0, 0))


@cache
def critical():
    # Interpolate at the integers 0 through 24 before reduction, including at 17.
    from itertools import combinations_with_replacement
    from flint import fmpz_mat, fmpz_poly

    mon = list(combinations_with_replacement(range(3), 3))
    def evaluate(a):
        g = [F[i]+2*a*F[i+1]+a*a*F[i+2] for i in range(7)]
        def row(terms):
            c = dict.fromkeys(mon, 0)
            for m, x in terms:
                c[tuple(sorted(m))] += x
            return list(c.values())

        r = range(3)
        b = [row(((i, j, k), g[j+k+l]) for j in r for k in r) for i in r for l in r]
        # det of the Hankel matrix of linear forms.
        def hankel(i, j, k):
            return (g[i]*g[2+j]*g[4+k]+2*g[1+i]*g[2+j]*g[3+k]
                    -g[i]*g[3+j]*g[3+k]-g[1+i]*g[1+j]*g[4+k]-g[2+i]*g[2+j]*g[2+k])
        b.append(row(((i, j, k), hankel(i, j, k)) for i in r for j in r for k in r))
        return int(fmpz_mat(b).det())

    values = [evaluate(i) for i in range(25)]
    d, r = fmpz_poly(), fmpz_poly([1])
    for i in range(25):
        assert values[0] % factorial(i) == 0
        d += r*(values[0]//factorial(i))
        r *= fmpz_poly([-i, 1])
        values = [b-a for a, b in zip(values, values[1:])]
    assert all(int(d(i)) == evaluate(i) for i in (-13, -2, 34))
    return d


def reduction(p):
    return nmod_poly([int(c) for c in critical()], p)


def cycles(p):
    d = reduction(p)
    assert d.degree() == 24 and d.gcd(d.derivative()).degree() == 0
    return sorted(g.degree() for g, _ in d.factor()[1])


def patterns(t=(3, 3, 3), lo=0, columns=()):
    if not any(t):
        reps = (tuple(sorted(tuple(c[i] for i in s) for c in columns)) for s in permutations(range(3)))
        if columns == min(reps):
            yield columns
    elif len(columns) < 8:
        for j in range(lo, len(COLUMNS)):
            b = COLUMNS[j]
            if all(x >= y for x, y in zip(t, b)):
                yield from patterns(tuple(x-y for x, y in zip(t, b)), j, columns+(b,))


def orbit(pattern):
    """Direct number of unordered selections with a given pattern."""
    m = len(pattern)
    placements = factorial(8)//factorial(8-m)//prod(factorial(v) for v in Counter(pattern).values())
    colors = prod(6//factorial(3-sum(c))//prod(map(factorial, c)) for c in pattern)
    stabilizer = sum(tuple(sorted(tuple(c[i] for i in s) for c in pattern)) == pattern
                     for s in permutations(range(3)))
    return placements*colors//stabilizer


def parts(pattern):
    a = [[] for _ in range(3)]
    for i, c in enumerate(pattern):
        k = i
        for j, n in enumerate(c):
            for _ in range(n):
                a[j].append(k)
                k += 8
    return a


def rank(matrix):
    m = [row[:] for row in matrix]
    r = 0
    for j in range(9):
        # fq_default(0) may be truthy in python-flint.
        pivot = next((i for i in range(r, 9) if not m[i][j].is_zero()), None)
        if pivot is None:
            continue
        m[pivot], m[r] = m[r], m[pivot]
        for i in range(r+1, 9):
            m[i] = [x*m[r][j]-y*m[i][j] for x, y in zip(m[i], m[r])]
        r += 1
    return r


@cache
def roots():
    p = 17
    d = reduction(p)
    t = d*pow(int(d[24]), -1, p)
    field = fq_default_ctx(p, modulus=fmpz_mod_poly_ctx(p)([int(x) for x in t]), var='a')
    return field, [field.gen()**(p**i) for i in range(24)]


def matrix(blocks):
    q, z = roots()
    m = []
    for a in blocks:
        v = [q(1)]
        for i in a+a:
            v = [x+y*z[i] for x, y in zip(v+[q(0)], [q(0)]+v)]
        m += [[q(0)]*k+v+[q(0)]*(2-k) for k in range(3)]
    return m


@cache
def results():
    return {a: rank(matrix(parts(a))) for a in patterns()}


if __name__ == '__main__':
    print('simple octad with a double root mod 101:', smooth(determinant(DOUBLE), Q))
    for p in PRIMES:
        print(p, cycles(p))
    print('orbits by number of columns and rank:', sorted(Counter(
        (len(a), r) for a, r in results().items()).items()))
    print('selections:', sum(orbit(a) for a in results()))
