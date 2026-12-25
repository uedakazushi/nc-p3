"""Three translated branch cones for one Hesse cubic and their inertia."""
from pathlib import Path
import sys
import sympy as sp
from sympy.combinatorics import Permutation, PermutationGroup

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plane_cayley_critical import X, hesse

q = sp.symbols('q:3')
a, k, r, s = sp.symbols('a k r s')


def vertex(t):
    return sp.Matrix([-(t*t*(q[i]**2+2*k*q[i-1]*q[i-2])+2*t*q[i-1]*q[i-2])/12
                      for i in range(3)])


def check_vertex():
    g, m = hesse(a)
    b = sp.Matrix(3, 3, lambda i, j: (-2*a**2*q[i] if i == j else a**3*q[3-i-j]))
    b /= 2*(1-a**3)
    t = (1+2*a**3)/(3*a**2)
    v = vertex(1/(k-a)).subs(k, t)
    f = sum(x**3 for x in X) - 3*t*sp.prod(X)
    quadratic = sum(q[i]*X[i-1]*X[i-2] for i in range(3))
    return tuple(map(sp.factor, [m.det()+a*a*f,
                                 (m.adjugate()*b).trace()+a*a*quadratic,
                                 (b.adjugate()*m).trace()+a*a*v.dot(sp.Matrix(X))]))


def check_difference():
    t = -r-s
    g, _ = hesse(k-1/t)
    target = g.subs(dict(zip(X, q)))*(r-s)*t/6
    return tuple(map(sp.factor, vertex(r)-vertex(s)-target))


def signed_swap(i, j, twist=False):
    p = list(range(8))
    for u in (0, 1):
        x, y = 2*i+u, 2*j+(u ^ int(twist))
        p[x], p[y] = y, x
    return Permutation(p)


def group():
    return PermutationGroup([signed_swap(i, i+1) for i in range(3)]
                            + [signed_swap(0, 1, True)])


if __name__ == '__main__':
    print('leading, quadratic, linear differences:', check_vertex())
    print('difference from the third net:', check_difference())
    print('signed-swap group:', group().order())
