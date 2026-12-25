"""Middle polar pairing, double plane and contracted section of a polar K3."""
from itertools import combinations_with_replacement
from pathlib import Path
import sys
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cubic_polar_net import B, F, Q, polar, smooth
from cubic_luroth import determinant, pencil
from cubic_luroth_k3 import surface

SPECIAL = (2, 1, 4, 0, 0, 0, -2, 3, -3)


def clebsch(f):
    return sp.expand(sum(z*polar(f[i:], Q) for i, z in enumerate(Q)))


def catalecticant(f):
    d = [sum(m) for m in combinations_with_replacement(range(3), 2)]
    return sp.Matrix([[f[i+j] for j in d] for i in d])


def derivatives(f):
    g = clebsch(f)
    a, b, c = [g.diff(i)/4 for i in Q]
    s, t = B
    y = surface(f)
    return (sp.expand(a*s*s+2*b*s*t+c*t*t-y),
            sp.expand(sp.discriminant(y.subs(s, 1), t)-4*(b*b-a*c)))


def coincidence(f, q):
    # Solve a_0 l_1 - a_1 l_0 = q^3 in monomial coordinates.
    a, b = pencil(f)
    columns = [list(z)+[0] if i == 0 else [0]+list(z) for z in (a, b) for i in (0, 1)]
    s, t = B
    cube = sp.Poly((q[0]*s*s+q[1]*s*t+q[2]*t*t)**3, s, t)
    target = sp.Matrix([cube.nth(6-i, i) for i in range(7)])
    solution = sp.linsolve((sp.Matrix(columns).T, target))
    if solution == sp.EmptySet:
        return None
    u, v, w, z = next(iter(solution))
    return sp.Matrix([[-w, -z], [u, v]])


if __name__ == '__main__':
    for f in (F, SPECIAL):
        print('rank, smooth trace, smooth polar quartic:',
              catalecticant(f).rank(), smooth(determinant(f), Q), smooth(clebsch(f), Q))
        print('projectivity for q=st:', coincidence(f, (0, 1, 0)))
    print('polar and branch identities:', derivatives(sp.symbols('f:9')))
