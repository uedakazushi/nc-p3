"""The twenty-four critical parameters of the family of polar cubics."""
from functools import cache
from itertools import combinations_with_replacement
from pathlib import Path
import sys
import sympy as sp
from flint import nmod_mat

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cubic_polar_net import F, B, Q, polar, smooth

s, t = B


def surface(f=F):
    a = [s*s*f[i]+2*s*t*f[i+1]+t*t*f[i+2] for i in range(7)]
    return polar(a, Q)


def nodes(f=F, p=101):
    # At (s,t)=(1,a), use v_i = Q_i, and F((s+tT)^2*T^i).
    def det(a):
        g = [f[i]+2*a*f[i+1]+a*a*f[i+2] for i in range(7)]
        base = list(combinations_with_replacement(range(3), 3))
        def row(terms):
            coeff = {m: 0 for m in base}
            for mon, c in terms:
                coeff[tuple(sorted(mon))] += int(c)
            return list(coeff.values())

        rows = [row(((i, j, k), g[j+k+l]) for j in range(3) for k in range(3))
                for i in range(3) for l in range(3)]
        jrow = row(((i, j, k), g[i]*g[2+j]*g[4+k]+2*g[1+i]*g[2+j]*g[3+k]
                     -g[i]*g[3+j]*g[3+k]-g[1+i]*g[1+j]*g[4+k]-g[2+i]*g[2+j]*g[2+k])
                   for i in range(3) for j in range(3) for k in range(3))
        return int(nmod_mat(rows+[jrow], p).det())
    n = 25
    samples = nmod_mat([[det(i)] for i in range(n)], p)
    vand = nmod_mat([[pow(i, j, p) for j in range(n)] for i in range(n)], p)
    coeff = vand.solve(samples)
    return sp.Poly(sum(int(coeff[i, 0])*t**i for i in range(n)), t, modulus=p)


@cache
def certificate(f=F, p=101):
    h = nodes(f, p)
    return h.degree(), h.gcd(h.diff()).degree(), h.LC()


def charts(f=F, p=101):
    h = surface(f)
    grad = [h.diff(u) for u in B+Q]
    for u in B:
        for v in Q:
            equations = [g.subs({u: 1, v: 1}) for g in grad]
            variables = [i for i in B+Q if i not in (u, v)]
            if not sp.groebner(equations, *variables, order='grevlex', modulus=p).contains(sp.Integer(1)):
                return False
    return True


if __name__ == '__main__':
    print('degree, gcd degree and leading term:', certificate())
    print('smooth in six charts:', charts())
