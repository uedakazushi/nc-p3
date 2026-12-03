#!/usr/bin/env python3
"""Exact controls for the residual point-jet matrices, over QQ.

The jet rows below model the special divisor and its two interpolating sections.
The complementary minors are checked in a separate Koszul block model at a
rational input. Neither model asserts a trigonal four-edge window exists.
"""
from itertools import combinations

import sympy as sp


s = sp.Symbol("s")


def companion(parts):
    modulus = sp.Poly(sp.prod((s-root)**n for root, n in enumerate(parts)), s)
    degree = modulus.degree()
    columns = [sp.eye(degree)[:,i] for i in range(1,degree)]
    columns.append(sp.Matrix([-modulus.nth(i) for i in range(degree)]))
    return sp.Matrix.hstack(*columns)


def jet_rows(parts, syzygy_degrees, functions):
    t = companion(parts)
    e = t.rows
    eye, zero = sp.eye(e), sp.zeros(e)
    f1, f2, f3 = functions(t)
    vec = eye[:,0]

    def relation(coordinate, multiplier, v):
        blocks = [-multiplier*v] + [sp.zeros(e,1) for _ in range(3)]
        blocks[coordinate] = v
        return sp.Matrix.vstack(*blocks).T

    # k=x1-h*f1. For the two HB generators use a+s*b and b, where
    # a=x2-h*f2 and b=x3-h*f3. This invertible change varies on the base jet.
    rows = [relation(1,f1,t**i*vec) for i in range(e)]
    small, large = syzygy_degrees
    for i in range(small):
        v = t**i * vec
        rows.append(relation(2,f2,v) + relation(3,f3,t*v))
    rows.extend(relation(3,f3,t**i*vec) for i in range(large))
    rows = sp.Matrix.vstack(*rows)
    assert rows.shape == (e+sum(syzygy_degrees),4*e)
    assert rows.rank() == 3*e

    quotient = sp.Matrix.hstack(eye, f1, f2, f3)
    assert rows*quotient.T == sp.zeros(rows.rows,e)
    assert quotient.rank() == e and quotient[:, :e] == eye
    assert all(t*f == f*t for f in (f1,f2,f3))
    assert sp.Matrix.hstack(*(t**i*vec for i in range(e))).rank() == e
    return (f1,f2,f3)


def complementary_minors(fns, width):
    e = fns[0].rows
    identity, zero = sp.eye(e), sp.zeros(e)
    z1,z2,z3 = [value*identity-f for value,f in zip((7,11,13),fns)]
    assert z1.det()
    d = sp.Matrix.vstack(z1,z2,z3,sp.zeros(width-2*e,e))
    core = sp.Matrix.vstack(sp.Matrix.hstack(z2,-z1,zero),
                            sp.Matrix.hstack(z3,zero,-z1))
    extra = list(range(1,width-2*e+1))
    mat = sp.diag(core, sp.diag(*extra))
    assert mat*d == sp.zeros(width,e)
    assert d.rows == width+e and mat.rank() == width and d.rank() == e
    common = z1.det()*sp.prod(extra)
    for retained in combinations(range(3*e), e):
        complement = [i for i in range(3*e) if i not in retained]
        # The diagonal auxiliary block occurs among all nonzero minors.
        # All complements that remove one of these auxiliary columns give
        # zero on both sides, because the corresponding row of D is zero.
        sign = (-1)**(sum(retained)-e*(e-1)//2)
        left = core[:,complement].det() * sp.prod(extra)
        right = sign * common * d[list(retained),:].det()
        assert left == right


def centralizer_counterexample():
    u, v = sp.zeros(3), sp.zeros(3)
    u[1,0] = v[2,0] = 1
    x = sp.Matrix(3,3,sp.symbols("c:9"))
    eqs = list(x*u-u*x) + list(x*v-v*x)
    coefficients = sp.linear_eq_to_matrix(eqs, list(x))[0]
    assert coefficients.rank() == 6
    basis = [sp.eye(3),u,v]
    assert sp.Matrix.hstack(*(a.reshape(9,1) for a in basis)).rank() == 3
    assert all(a*u == u*a and a*v == v*a for a in basis)
    a,b = sp.symbols("a b")
    assert (a*u+b*v)**2 == sp.zeros(3)
    # Thus every element of the centralizer has minimal degree at most two.


families = {
    "immersed": lambda t: (t, t**2+sp.eye(t.rows), t**3-t),
    "constant": lambda t: (sp.zeros(t.rows),sp.zeros(t.rows),sp.zeros(t.rows)),
    "zero tangent": lambda t: (t**2, 2*t**2, 3*t**2),
}


if __name__ == "__main__":
    checks = 0
    for profile, degrees in [((3,3,4),(4,6)), ((3,3,4),(5,5)),
                             ((3,3,5),(5,6)), ((3,4,4),(4,7)), ((3,4,4),(5,6))]:
        width = sum(profile)
        partitions = [(2,),(1,1)] if width == 10 else [(3,),(1,2),(1,1,1)]
        for parts in partitions:
            for name, functions in families.items():
                fns = jet_rows(parts,degrees,functions)
                if name == "immersed":
                    complementary_minors(fns,width)
                checks += 1
    centralizer_counterexample()
    print(f"PASS: {checks} exact split/ramified/constant jet models over QQ.")
    print("PASS: complementary minors in Koszul block controls and noncyclic centralizer obstruction.")
