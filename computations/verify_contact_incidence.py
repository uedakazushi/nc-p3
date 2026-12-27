"""Integral tritangent relations and graph checks for normalized incidence."""
from itertools import combinations

from sympy import ZZ, Matrix, diag, eye, ones, symbols, cancel
from sympy.matrices.normalforms import smith_normal_form


def incidence():
    d, *e = [eye(7).col(i) for i in range(7)]
    total = sum(e, 0*d)
    lines = e + [d-i-j for i, j in combinations(e, 2)] + [2*d-total+i for i in e]
    l = Matrix.hstack(*lines)
    n = l.T*diag(1, *([-1]*6))*l+eye(27)
    return n, l.row_join(3*d-total)


def triangles():
    n, classes = incidence()
    triples = [c for c in combinations(range(27), 3)
               if all(n[i, j] for i, j in combinations(c, 2))]
    m = Matrix([[int(i in t) for i in range(27)]+[-1] for t in triples])
    invariants = smith_normal_form(m, domain=ZZ)
    return m.rows, (classes*m.T).is_zero_matrix, [
        abs(x) for x in invariants.diagonal() if x]


def spectrum():
    n, _ = incidence()
    bounds = {sum(n[i, k] == n[j, k] for k in range(27))
              for i, j in combinations(range(27), 2)}
    return ((n*n-5*eye(27)+4*n-5*ones(27)).is_zero_matrix,
            27-(n+5*eye(27)).rank(), bounds)


def forbidden():
    h = symbols('h')
    w = 4*h/(h-4)
    j = 256*(h-3)**3/(h-4)
    return cancel((w-3)*(h-4)), j.subs(h, -12)
