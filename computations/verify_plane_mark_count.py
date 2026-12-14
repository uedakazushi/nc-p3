#!/usr/bin/env python3
"""Exact checks for the plane cubic markings, over polynomial rings over QQ."""
from itertools import combinations
from collections import Counter
import sympy as S

a, b, c, d, e, A, B, C, D = S.symbols("a b c d e A B C D")
t, u, y, z = v = S.symbols("t u y z")
l, H = a*z+b*y+d*u+e*t, A*z+B*y+C*u+D*t


def jacobi():
    # In the ordered basis, [z,u]=t*l, [z,y]=u*l+t*H, [y,u]=t^2.
    # The ordered product u*l occurs unchanged in the two opposite terms.
    first = u*t*(a*l+b*t)+t*t*(A*l+B*t)
    second = t*(-a*(u*l+t*H)+d*t*t)
    residue = b*u+A*l-a*H+(B+d)*t
    assert S.expand(first+second-t*t*residue) == 0
    for rule in [{b: 0, d: 0, e: 0, A: 0, B: 0, C: 0, D: 0},
                 {a: 0, b: 0, d: 1, e: 0, A: 0, B: -1, C: 0, D: 0}]:
        assert S.expand(residue.subs(rule)) == 0
    assert S.expand(residue.subs({a: 0, b: 0, d: 1, e: 0})) == A*u+B*t+t


def check_jet(first):
    linear, extra = (a*z, 0) if first else (u, -y)
    zz = {(2, 1): t*t, (3, 1): t*linear, (3, 2): u*linear+t*extra}

    def product(x, w):
        # Multiplication of two linear forms written in ordered degree two.
        x, w = S.sympify(x), S.sympify(w)
        return S.expand(x*w+sum(x.coeff(v[i])*w.coeff(v[j])*val
                                for (i, j), val in zz.items()))

    jet = [t, u, y]
    action = [v, (0, 0, t, linear), (0, -t, -u, extra)]
    if not first:
        jet.append(z)
        action.append((0, 0, 0, -t))
    for degree, coeff in enumerate(jet):
        for i, x in enumerate(v):
            rhs = sum(product(jet[degree-k], action[k][i]) for k in range(degree+1))
            assert S.expand(product(x, coeff)-rhs) == 0
    # At the next order x=u forces equal lifts mod t. For x=y check
    # the indicated monomial of the defect, allowing arbitrary lifts.
    w = A*u+B*y+C*z
    defect = product(y, w)-product(w, y)
    for k in range(1, len(jet)):
        defect -= product(jet[-k], action[k][2])
    monomial = u*u if first else u*y
    assert S.Poly(defect.subs(t, 0), u, y, z).coeff_monomial(monomial) == 1


def grid():
    pts = [(1, i, j) for i in range(2) for j in range(2)]
    pts.extend([(0, 1, 0), (0, 0, 1), (0, b, 1)])
    triples = {ids: S.Matrix([pts[i] for i in ids]).det()
               for ids in combinations(range(7), 3)}
    changes = Counter()
    for value in triples.values():
        if value != 0:
            p = S.Poly(value, b)
            assert p.degree() <= 1
            changes.update(k for k in S.roots(p, b) if k != 0)
    assert changes == {-1: 1, 1: 1}
    assert list(triples.values()).count(0) == 5
    for sign in (-1, 1):
        lines = [ids for ids, val in triples.items() if val.subs(b, sign) == 0]
        counts = Counter(i for ids in lines for i in ids)
        frame = [i for i in counts if counts[i] == 3]
        assert len(frame) == 4
        assert all(len(set(ids) & set(frame)) == 2 for ids in lines)


if __name__ == "__main__":
    assert __debug__
    jacobi()
    check_jet(True)
    check_jet(False)
    grid()
    print("PASS: Jacobi, both universal local jets, next obstructions and 35 triples.")
