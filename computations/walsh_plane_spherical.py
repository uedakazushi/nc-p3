"""Chern normalization and a degeneration of the degree-one conic bundle."""

from pathlib import Path
import sys

from sympy import Matrix, symbols

sys.path.insert(0, str(Path(__file__).resolve().parent))
from walsh_plane_bitangents import K, exceptional, inner, residue
from walsh_plane_odd import plane_groups


def types():
    """d modulo 2, normalized c2 and number of choices of normalized c1."""
    out = {z: (0, tuple(g)) for z, g in plane_groups().items()}
    for e in exceptional():
        out[residue(e)] = (1, (e,))
    return out


def euler(r, s, u, v, xy):
    """Euler form of Mukai vectors (r,x,s) and (u,y,v), with xy=x.y."""
    return r*v+s*u-xy


def conic():
    """Cokernel and its transpose specialize to the two multidegrees."""
    x, y, z, s = symbols('x y z s')
    return Matrix([[x, s*z], [z, y]]), (x, y, z, s)


def jets():
    matrix, (x, y, z, s) = conic()
    t = symbols('t')
    fixed = matrix.subs({x: t, y: t, z: 1, s: 0})
    return t, fixed, Matrix([[1, -t]])*fixed


if __name__ == '__main__':
    table = types()
    print('c2, classes, representatives:', [
        (i, sum(k == i for k, _ in table.values()),
         sum(len(g) for k, g in table.values() if k == i)) for i in (0, 1)])
    print('conic:', conic()[0].det(), 'ramification:', jets()[2])
