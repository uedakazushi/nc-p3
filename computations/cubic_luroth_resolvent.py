"""Residual triples recovered by a pair of binary quartics."""
from collections import Counter
from functools import cache
from pathlib import Path
import sys
from flint import fq_default_ctx, fmpz_mod_poly_ctx

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cubic_luroth_residual import reduction
from cubic_luroth_values import GENUINE, parts, patterns

P = 71


@cache
def roots():
    d = reduction(P)
    assert d.degree() == 24 and [(h.degree(), e) for h, e in d.factor()[1]] == [(24, 1)]
    t = d*pow(int(d[24]), -1, P)
    field = fq_default_ctx(P, modulus=fmpz_mod_poly_ctx(P)([int(c) for c in t]), var='z')
    return field, [field.gen()**(P**i) for i in range(24)]


@cache
def form(indices):
    field, z = roots()
    zero = field(0)
    v = [field(1)]
    for i in indices:
        v = [x-y*z[i] for x, y in zip(v+[zero], [zero]+v)]
    return v


def shifts(v, n):
    zero = roots()[0](0)
    return [[zero]*i+v+[zero]*(n-1-i) for i in range(n)]


def quartics(blocks):
    # Solve c l^2 = a q1 + b q2 for q1,q2 as binary quadratics in l.
    cols = [u for block in blocks for u in shifts(form(tuple(block)), 3)]
    m = [list(r) for r in zip(*cols)]
    for k in range(6):
        j = next(j for j in range(k, 6) if not m[j][k].is_zero())
        m[j], m[k] = m[k], m[j]
        m[k] = [x/m[k][k] for x in m[k]]
        for j in range(6):
            if j != k:
                m[j] = [x-y*m[j][k] for x, y in zip(m[j], m[k])]
    q = [[r[6], 2*r[7], r[8]] for r in m]

    def discriminant(a, b, c):
        return [sum(b[i]*b[k-i]-4*a[i]*c[k-i] for i in range(3) if 0 <= k-i < 3)
                for k in range(5)]
    return discriminant(*q[:3]), discriminant(*q[3:])


def rank(rows):
    m = [list(row) for row in rows]
    r = 0
    for j in range(len(m[0])):
        k = next((i for i in range(r, len(m)) if not m[i][j].is_zero()), None)
        if k is None:
            continue
        m[k], m[r] = m[r], m[k]
        for i in range(r+1, len(m)):
            m[i] = [x*m[r][j]-y*m[i][j] for x, y in zip(m[i], m[r])]
        r += 1
        if r == len(m):
            break
    return r


def test_blocks(blocks):
    if len(blocks[0]) == 5:
        return rank([form(tuple(b)) for b in blocks])
    a, b = quartics(blocks)
    return rank(shifts(a, 4)+shifts(b, 4))


@cache
def cases(k):
    return {a: test_blocks(parts(a)) for a in patterns(t=(k, k, k))}


if __name__ == '__main__':
    for k in (3, 5):
        print(k, sorted(Counter((len(a), r) for a, r in cases(k).items()).items()))
    print('common zero for:', [a for a, r in cases(3).items() if r < 8])
