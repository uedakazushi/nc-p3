"""Exact rank certificate for a contact Prym, using requirements-symbolic.txt.

Run python3 computations/verify_cubic_prym_jet.py.
All polynomial and matrix operations in the example take place over F_1009.
The six rows of the vertical variation include the scaling direction.
"""

from functools import lru_cache
from itertools import combinations

from flint import nmod_mat
import sympy as sp


P = 1009
ROOT = 374
# The example with two admissible polarizations in cubic_four_category.tex.
KAPPA = 5 * pow(3, -1, P) % P
ALPHA = (1, 0, 1)
HALF = pow(2, -1, P)
BETA = (-HALF, HALF, -4)
I = range(6)
X, Y, Z = VAR = sp.symbols("x y z")
F = X**3 + Y**3 + Z**3 - 3*KAPPA*X*Y*Z


def branch(a, b):
    return sum(a[i]**2 * t**4
               - 2*a[i-1]*a[i-2] * VAR[i-1]**2 * VAR[i-2]**2
               + b[i]*t*X*Y*Z for i, t in enumerate(VAR))


def partials():
    a, b = sp.symbols("a:3"), sp.symbols("b:3")
    g = branch(a, b)
    values = dict(zip(a + b, ALPHA + BETA))
    return tuple(g.diff(t).subs(values) for t in a + b)


def tangent(c):
    """Tangent at P_c = (1,-c,0), with divisor 3 P_c."""
    return X + c*c*Y + KAPPA*c*Z


def cubics(i, j):
    """A basis of plane cubics on D vanishing at P_i + 2 P_j."""
    # X^3 eliminated via F. The affine parameter on the tangent is Z.
    monomials = [X**h * Y**t * Z**(3-h-t)
                 for h in range(3) for t in range(4-h)]
    rows = [[int(f.subs({X: 1, Y: -c, Z: 0})) for f in monomials]
            for c in (i, j)]
    substitution = {X: 1, Y: -j-KAPPA*j*j*Z}
    rows.append([int(f.subs(substitution).expand().coeff(Z, 1)) for f in monomials])
    mat = nmod_mat(rows, P)
    kernel, dim = mat.nullspace()
    assert dim == 6 and (mat * kernel).rank() == 0
    return tuple(sum(int(kernel[u, v])*f for u, f in enumerate(monomials))
                 for v in I)


@lru_cache(None)
def data():
    """Return the products restricted to the branch and six residue matrices."""
    assert sp.isprime(P) and (ROOT**2 + ROOT + 1) % P == 0
    assert (KAPPA**3 - 1) % P
    g = branch(ALPHA, BETA)
    # The affine algebra is monogenic, separable, and already has length 12.
    rel, h = sp.groebner([f.subs(Z, 1) for f in (F, g)], Y, X, modulus=P).polys
    assert rel.LM().exponents == (1, 0) and rel.LC() == 1
    h = sp.Poly(h.as_expr(), X, modulus=P)
    assert h.degree() == 12 and h.is_sqf and h.LC() == 1
    t = sp.Poly(Y-rel.as_expr(), X, modulus=P)

    def value(f):
        terms = sp.Poly(f.subs(Z, 1), X, Y, modulus=P).terms()
        return sum((int(c)*sp.Poly(X**u, X, modulus=P)*t**v
                    for (u, v), c in terms), sp.Poly(0, X, modulus=P)) % h

    assert value(F).is_zero and value(g).is_zero
    v = [value(f) for f in cubics(1, ROOT)]
    w = [value(f) for f in cubics(ROOT, 1)]
    products = [a*b % h for a in v for b in w]
    restriction = nmod_mat([[int(q.nth(i)) for q in products] for i in range(12)], P)
    derivative = F.diff(Y)*g.diff(X) - F.diff(X)*g.diff(Y)
    denom = (value(derivative)**2 * value(tangent(1)*tangent(ROOT))) % h
    inv = sp.invert(denom, h)
    assert (inv * denom % h).is_one
    # Trace(r) is the coefficient of X^11 in r h' modulo the monic h.
    weight = inv*h.diff() % h
    variation = [value(f)*weight % h for f in partials()]
    rows = [[int((q*c % h).nth(11)) for q in products] for c in variation]
    return restriction, nmod_mat(rows, P)


def exchange(u):
    return nmod_mat([[row[j*6+i] for i in I for j in I] for row in u.tolist()], P)


def relations(u):
    """Exterior differential, then contraction by all triples of dual basis vectors."""
    triples = list(combinations(I, 3))
    entries = []
    for h, indices in enumerate(combinations(I, 4)):
        for j, i in enumerate(indices):
            pos = triples.index(indices[:j] + indices[j+1:])
            entries.append((h, i, pos, (-1)**j))
    mat = nmod_mat(20*u.nrows(), 90, P)
    for h, i, pos, sign in entries:
        for row in range(u.nrows()):
            for v in I:
                mat[pos*u.nrows()+row, 6*h+v] = sign*int(u[row, 6*i+v])
    kernel, size = mat.nullspace()
    assert (mat*kernel).rank() == 0
    c = nmod_mat(20*size, 36, P)
    for h, i, pos, sign in entries:
        for row in range(size):
            for v in I:
                c[pos*size+row, 6*i+v] = sign*int(kernel[6*h+v, row])
    assert (u*c.transpose()).rank() == 0
    return size, c


def intertwiner_dimension(u):
    """Solve b T = T a for each symmetric block matrix T."""
    equations = nmod_mat(144*u.nrows(), 288, P)
    for r, row in enumerate(u.tolist()):
        form = nmod_mat(12, 12, P)
        for i in I:
            for j in I:
                form[i, j+6] = form[j+6, i] = row[6*i+j]
        for i in range(12):
            for j in range(12):
                index = 144*r + 12*i + j
                for h in range(12):
                    equations[index, 12*i+h] = form[h, j]
                    equations[index, 144+12*h+j] = -form[i, h]
    return 288 - equations.rank()


def main():
    restriction, u = data()
    assert restriction.rank() == 11 and u.rank() == 5
    assert (nmod_mat([[*ALPHA, *(2*b for b in BETA)]], P)*u).rank() == 0
    for block in (u, exchange(u)):
        size, contracted = relations(block)
        assert (size, contracted.rank()) == (6, 24)
    assert intertwiner_dimension(u) == 2
    print("F_1009: 12 distinct points, 5 tangent directions, "
          "kernel 6 and contraction 24 in both orders, intertwiner dimension 2.")


if __name__ == "__main__":
    main()
