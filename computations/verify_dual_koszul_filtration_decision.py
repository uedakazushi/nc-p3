#!/usr/bin/env python3
"""Exact controls for the finite hyperplane-pencil decision and projective pruning.

These controls test the transition algorithm independently of whether a prescribed
rank-two pairing system is induced by a quadratic Frobenius window. The separate
dual-plane checker supplies the positive algebra example.
"""

from collections import defaultdict

import sympy as sp


I = sp.eye(4)


def ray(x):
    x = sp.Matrix(x)
    first = next(t for t in x if t)
    return tuple(t/first for t in x)


def normal(A):
    basis = A.T.nullspace()
    assert len(basis) == 1
    return ray(basis[0])


def T(U, r, source):
    intersection = sp.Matrix([source]).nullspace()
    x = next(x for x in intersection if U.row_join(x).rank() == 3)
    return ray(r.T*x)


def inverse_T(U, r, target):
    x, free = r.T.gauss_jordan_solve(sp.Matrix(target))
    x = x.subs({t: 0 for t in free})
    return normal(U.row_join(x))


def cycle(graph, vertices):
    visiting, finished = set(), set()

    def visit(vertex):
        if vertex in visiting:
            return True
        if vertex in finished:
            return False
        visiting.add(vertex)
        if any(visit(v) for v in graph[vertex]):
            return True
        visiting.remove(vertex)
        finished.add(vertex)
        return False

    return any(visit(v) for v in vertices)


def decision(planes, relations):
    free, forced = defaultdict(list), defaultdict(list)
    targets = set()
    for (i, j), U in planes.items():
        r = relations[i, j]
        assert r.rank() == 2 and U.T*r == sp.zeros(2, 4)
        B = sp.Matrix.hstack(*r.nullspace())
        for (k, l), V in planes.items():
            if k != (i+1) % 4:
                continue
            span = B.row_join(V)
            rk = span.rank()
            if rk == 2:
                free[i, j].append((k, l))
            elif rk == 3:
                end = normal(span)
                start = inverse_T(U, r, end)
                assert T(U, r, start) == end
                forced[i, j].append((start, ((k, l), end)))
                targets.add(((k, l), end))
    if cycle(free, planes):
        return "free"
    graph = defaultdict(list)
    for target in targets:
        here, h = target
        for _ in range(len(planes)):
            graph[target].extend(end for start, end in forced[here] if h == start)
            if not free[here]:
                break
            assert len(free[here]) == 1
            h = T(planes[here], relations[here], h)
            here = free[here][0]
        else:
            raise AssertionError("a free circuit escaped the cycle test")
    return "forced" if cycle(graph, targets) else "empty"


def controls():
    U = I[:, [0, 1]]
    planes = {(i, 0): U for i in range(4)}
    e = [I[:, j] for j in range(4)]
    # B=<e1,e3>. The sole allowed hyperplane contains U+B and is fixed.
    matching = e[2]*e[3].T+e[3]*e[1].T
    mismatch = e[2]*e[1].T+e[3]*e[3].T
    identity = e[3]*e[2].T-e[2]*e[3].T
    quarter = e[2]*e[2].T+e[3]*e[3].T
    values = lambda ms: {(i, 0): m for i, m in enumerate(ms)}
    assert decision(planes, values([matching]*4)) == "forced"
    assert decision(planes, values([matching]*3+[mismatch])) == "empty"
    assert decision(planes, values([identity, matching, identity, matching])) == "forced"
    assert decision(planes, values([identity, matching, quarter, matching])) == "empty"
    print("PASS forced circuit, incompatible singleton, and alternating free/forced runs.")
    assert decision(planes, values([identity, identity, identity, quarter])) == "free"
    h = ray([0, 0, 1, sp.I])
    result = h
    for m in [identity, identity, identity, quarter]:
        result = T(U, m, result)
    assert result == h
    z = sp.symbols('z')
    assert sp.Poly(z**2+1, z, domain=sp.QQ).is_irreducible
    print("PASS unrestricted free circuit with a fixed hyperplane defined over a quadratic extension.")

    # In a projective pencil with diagonal transition [a:b] -> [b:a], retain
    # only states with a^2=b^2 or b=0. The isolated b=0 is rejected at the
    # first projection. Algebraic substitution computes the exact inverse image.
    a, b = sp.symbols('a b')
    cut = b*(a**2-b**2)
    inv = cut.xreplace({a: b, b: a})
    retained = sp.gcd(cut, inv)
    assert sp.expand(retained-(a**2-b**2)) == 0
    assert sp.rem(retained.xreplace({a: b, b: a}), retained, a) == 0
    print("PASS exact closed-support stabilization on a projective pencil.")


if __name__ == '__main__':
    controls()
