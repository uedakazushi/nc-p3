"""Normal classes and determinant divisors of the eight minimal sections."""

from pathlib import Path
import sys

from sympy import expand, symbols

sys.path.insert(0, str(Path(__file__).resolve().parent))
from walsh_plane_odd import K, edges, inner, plane_groups, sub


def cone():
    v, t, a, m, b = symbols('v t a m b')
    w, u = a*v+m*t, a*a*v+2*a*m*t
    return (expand(u*v-w*w+b*t*t-(b-m*m)*t*t),
            expand(u-a*(w+m*t)), expand(u-2*a*m*t-a*a*v))


def minimal(g, i):
    """c1(V), line subbundles M_j and determinant divisors."""
    d = g[i]
    lines = [tuple(u//2 for u in sub(d, v)) for v in g]
    divisors = {pair: sub(sub(d, lines[j]), lines[k])
                for pair in edges(g) for j, k in [pair]}
    return d, lines, divisors


def chi_negative(d):
    return 1+(inner(d, d)-inner(K, d))//2


if __name__ == '__main__':
    groups = plane_groups()
    print('projectivizations and bundles:', len(groups), sum(map(len, groups.values())))
    print('chi(-d):', sorted({chi_negative(d) for g in groups.values() for d in g}))
    print('cone chart equations:', cone())
