"""Ten lines on polarized Enriques surfaces of the rank-six reflection locus.

Exact rational examples. The test for a polar cubic assumes the open
condition in thm:reflection-reye when used to count lines.
"""
from itertools import combinations_with_replacement, permutations, product

import sympy as sp

Z = sp.symbols("z1:5")
FIVE = Z + (-sum(Z),)
Q = tuple(a*b for a, b in combinations_with_replacement(Z, 2))
C = tuple(a*b*c for a, b, c in combinations_with_replacement(Z, 3))


def _rational_b(b):
    b = tuple(map(sp.sympify, b))
    if len(b) != 5 or any(t.is_Rational is not True or not t for t in b):
        raise ValueError("five nonzero rational coefficients required")
    return b


def smooth(b):
    """The signed-sum criterion, including nonsquare and negative entries."""
    roots = tuple(map(sp.sqrt, _rational_b(b)))
    # Over QQ, sympy normalizes each root to a rational multiple of the
    # principal root of a square-free integer. Distinct classes are independent.
    return all(roots[0] + sum(e*r for e, r in zip(signs, roots[1:], strict=True))
               != 0 for signs in product((-1, 1), repeat=4))


def sylvester(b):
    """Return equation of cubic, polar system basis, and Hessian equation."""
    b = _rational_b(b)
    if not smooth(b):
        raise ValueError("the signed sum vanishes, so the polar system has a base point")
    f = sum(z**3/d for z, d in zip(FIVE, b, strict=True))
    h = sum(b[i]*sp.prod(FIVE[:i]+FIVE[i+1:]) for i in range(5))
    return f, tuple(f.diff(z)/3 for z in Z), h


def permutations_to(b, c):
    """Isomorphisms of smooth members, up to translation of the index."""
    b, c = _rational_b(b), _rational_b(c)
    if not (smooth(b) and smooth(c)):
        raise ValueError("expected smooth members")
    return [p for p in permutations(range(5))
            if all(b[p[i]]*c[0] == b[p[0]]*c[i] for i in range(1, 5))]


def _coefficients(q):
    if sp.sympify(q).has(sp.Float):
        raise ValueError("expected exact coefficients")
    p = sp.Poly(q, *Z, domain=sp.QQ)
    if p.total_degree() != 2 or not p.is_homogeneous:
        raise ValueError("expected a nonzero quadratic form")
    return [p.coeff_monomial(m) for m in Q]


def polar_cubics(web):
    """Basis of the space of cubic equations with all polars in this web."""
    rows = sp.Matrix([_coefficients(q) for q in web])
    if rows.rows != 4 or rows.rank() != 4:
        raise ValueError("four independent quadrics required")
    constraints = sp.Matrix.vstack(*(v.T for v in rows.nullspace()))
    diff = [sp.Matrix([_coefficients(m.diff(z)) if z in m.free_symbols
                       else [0]*len(Q) for m in C]).T for z in Z]
    test = sp.Matrix.vstack(*(constraints*d for d in diff))
    return [sp.expand(sp.Matrix(C).dot(v)) for v in test.nullspace()]
