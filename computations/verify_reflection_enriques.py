"""Checks in the simultaneous diagonal presentation and the incidence graph."""
from itertools import combinations

import sympy as sp

from reflection_enriques import (Z, FIVE, polar_cubics, sylvester,
                                 permutations_to, smooth)


def forms_at(point):
    return {z: point[i] for i, z in enumerate(Z)}


def verify():
    b = sp.symbols("b1:6")
    f = sum(z**3/t for z, t in zip(FIVE, b, strict=True))
    h = sum(b[i]*sp.prod(FIVE[:i]+FIVE[i+1:]) for i in range(5))
    polar = sp.Matrix([f.diff(z)/3 for z in Z])
    e = polar.jacobian(Z)/2
    assert sp.cancel(e.det(method="berkowitz")*sp.prod(b)-h)==0
    assert (e-sp.hessian(f, Z)/6).applyfunc(sp.expand)==sp.zeros(4)
    cross = [(a, b) for a, b in combinations(range(5), 2)]
    points = {p: sp.Matrix([int(i==p[0])-int(i==p[1]) for i in range(4)])
              for p in cross}
    mats = {p: e.subs(forms_at(v)) for p, v in points.items()}
    edges = []
    for p, q in combinations(cross, 2):
        kills = (mats[p]*points[q]).applyfunc(sp.expand)==sp.zeros(4, 1)
        assert kills == set(p).isdisjoint(q)
        if kills:
            edges.append((p,q))
    assert len(edges)==15
    assert all(m.rank()==2 for m in mats.values())
    # Tangent quadratic term of the determinant at every node is nonsingular
    # on the projective tangent space. Check transversality with the 3-by-3
    # restrictions on the kernel, using the actual polars.
    coeff = [e.diff(z) for z in Z]
    for p in cross:
        nbrs = [q for q in cross if set(p).isdisjoint(q)]
        K = sp.Matrix.hstack(*(points[q] for q in nbrs))
        assert K.rank()==2
        K = K[:, :2]
        assert (mats[p]*K).applyfunc(sp.expand)==sp.zeros(4,2)
        restricted = sp.Matrix([(K.T*m*K).reshape(1,4).tolist()[0] for m in coeff])
        assert restricted.rank()==3
    b0 = (1, 1, 1, 1, 1)
    b1 = (1, 2, 3, 5, 7)
    assert smooth(b0) and smooth(b1) and not smooth((1, 1, 1, 1, 4))
    for b0i, count in ((b0, 120), (b1, 1)):
        g, j, _ = sylvester(b0i)
        basis = polar_cubics(j)
        assert len(basis)==1
        assert not sp.cancel(g/basis[0]).free_symbols
        assert len(permutations_to(b0i, b0i))==count
    assert not permutations_to(b0, b1)
    print("symbolic Hessian, 10 points, 10 surjective restrictions and 15 edges")
    print("unique polar cubics for 2 smooth examples, stabilizer orders 120 and 1")


if __name__=="__main__":
    verify()
