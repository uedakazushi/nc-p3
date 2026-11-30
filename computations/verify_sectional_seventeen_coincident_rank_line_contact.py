"""Exact jet certificates for the rank-three contact and reducible residual tests."""

from itertools import combinations_with_replacement
from math import comb

from sympy import Poly, symbols

from verify_sectional_seventeen_five_centre_quadric_chart import (
    KNOTS, PRIME, evaluate, interpolation, row_basis,
)
from verify_sectional_seventeen_smooth_cubic_projection_pencils import null_basis
from verify_sectional_seventeen_triple_cluster_rank import curve_jets, jets, powers

z, w = symbols("z w")


def coefficients(expr, monomials):
    poly = Poly(expr, z, w)
    values = [poly.coeff_monomial(z**i*w**j) for i, j in monomials]
    return [int(v.p)*pow(int(v.q), -1, PRIME) % PRIME for v in values]


def check_five():
    first, *v = interpolation(1, 2)
    second, *u = interpolation(2, 1)
    mons = [(i, j) for i in range(4) for j in range(4)]
    product = coefficients(first*second, mons)
    au = [coefficients(first*f, mons) for f in u]
    bv = [coefficients(second*f, mons) for f in v]
    profiles = [(a, b) for a, b in combinations_with_replacement(range(5), 2) if a+b <= 5]
    assert len(profiles) == 11
    for a, b in profiles:
        lam = [0 if i < a else i+1 for i in range(5)]
        mu = [0 if a <= i < a+b else 2*i+3 for i in range(5)]
        sections = [product]+[[mu[i]*c-lam[i]*d for c, d in zip(au[i], bv[i])]
                              for i in range(5)]
        for n, pt in enumerate(KNOTS):
            az, aw, bz, bw = [evaluate(f.diff(t), *pt) for f in (first, second) for t in (z, w)]
            assert all(value % PRIME for value in (az, aw, bz, bw))
            x = (bw*lam[n]-aw*mu[n]) % PRIME
            y = (az*mu[n]-bz*lam[n]) % PRIME
            nx, ny = (0, 1) if x else (1, 0)
            assert (x*ny-y*nx) % PRIME
            rows = []
            for degree in range(1, 5):
                for e in range(min(degree, 4-degree)+1):
                    # Coefficient of t**(degree-1)*s**e after the first blowup.
                    row = [0]*len(mons)
                    for i in range(degree+1):
                        j = degree-i
                        factor = sum(comb(i, k)*comb(j, e-k)*x**(i-k)*y**(j-e+k)*nx**k*ny**(e-k)
                                     for k in range(max(0, e-j), min(i, e)+1))
                        row = [c+factor*d for c, d in zip(row, jets(mons, pt, i, j))]
                    rows.append([sum(c*d for c, d in zip(row, sec)) % PRIME for sec in sections])
            expected = 5 if b == 4 and a <= n < a+b else 6
            assert len(row_basis(rows)) == expected, (a, b, n)


def weighted_terms(mons, pt, arc, order, weight):
    """Taylor rows of t**a * normal**b with a + weight*b < order."""
    rows = []
    for j in range((order-1)//weight+1):
        diff_mons = [(i, max(b-j, 0)) for i, b in mons]
        for row in curve_jets(diff_mons, pt, arc, order-j*weight):
            rows.append([int(val)*comb(b, j) if b >= j else 0 for val, (_, b) in zip(row, mons)])
    return rows


def triple_conditions(k, d, other, outer_start):
    mons = powers(6)
    sites = [(0, 0), (2, 0), (1, 1), (3, 9), (4, 16)]
    o = (5, 7 if k == 0 else 25)
    arc = [10 if k == 2 else 2, 3, 4]
    terminals = [(o, arc, k+2)]
    rows = [jets(mons, p, a, b) for p in sites for a, b in ((0, 0), (1, 0), (0, 1))]
    rows += [jets(mons, sites[0], a, b) for a, b in ((2, 0), (3, 0), (1, 1))]
    if d:
        rows += curve_jets(mons, sites[0], [0, 1], 4+d)[4:]
    for t, length in enumerate(other, outer_start):
        terminals.append(((t, t*t), [2*t, 1], length))
    for p, slopes, length in terminals:
        rows += curve_jets(mons, p, slopes, length)
    return mons, sites, terminals, [[int(v) for v in row] for row in rows]


def multiplicities(poly, point, slopes):
    local = poly.as_expr().subs({z:z+point[0], w:w+point[1]}, simultaneous=True)
    local = Poly(local, z, w, modulus=PRIME)
    result = []
    for slope in [*slopes, None]:
        mult = min(sum(ij) for ij, coeff in local.terms())
        result.append(mult)
        if slope is not None:
            local = Poly(sum(c*z**(i+j-mult)*(slope+w)**j for (i, j), c in local.terms()),
                         z, w, modulus=PRIME)
    return result


def check_quartic(k):
    mons, sites, terminals, rows = triple_conditions(k, 0, (2,) if k == 0 else (), 8)
    pt, slopes, length = terminals[-1]
    rows += weighted_terms(mons, pt, slopes, length+3, length)
    solutions = null_basis(rows, len(mons))
    assert len(solutions) == 1
    sextic = Poly(sum(c*z**i*w**j for c, (i, j) in zip(solutions[0], mons)), z, w, modulus=PRIME)
    quartic = sextic.exquo(Poly(w-z**2, z, w, modulus=PRIME))
    assert quartic.total_degree() == quartic.degree(w) == 4
    assert quartic.eval({z:0, w:0}) == 0 and quartic.diff(w).eval({z:0, w:0}) != 0
    sample = 6 if k == 0 else 18
    assert Poly(quartic.as_expr().subs(z, sample), w, modulus=PRIME).is_irreducible
    first = multiplicities(quartic, sites[0], [0])
    others = [multiplicities(quartic, p, [])[0] for p in sites[1:]]
    chains = [multiplicities(quartic, p, arc[:m-1]) for p, arc, m in terminals]
    assert first == [1, 1] and others == [2, 1, 1, 1]
    assert chains == ([[1, 1], [2, 1]] if k == 0 else [[2, 1, 1, 1]])
    assert 6*4-2*(sum(first)+sum(others))-sum(map(sum, chains)) == 5


def check_triple():
    profiles = [(0, 0, (1, 1)), (0, 0, (2,)), (0, 1, (1,)), (0, 2, ()),
                (1, 0, (1,)), (1, 1, ()), (2, 0, ())]
    for k, d, other in profiles:
        mons, _, terminals, rows = triple_conditions(k, d, other, 6)
        assert len(null_basis(rows, len(mons))) == 6
        for i, (p, arc, length) in enumerate(terminals):
            extra = weighted_terms(mons, p, arc, length+3, length)
            dim = len(null_basis(rows+extra, len(mons)))
            exceptional = (k == 2 and i == 0) or (other == (2,) and i == 1)
            assert dim == int(exceptional), (k, d, other, i)
    for k in (0, 2):
        check_quartic(k)


if __name__ == "__main__":
    check_five()
    check_triple()
    print("Verified contact jets on 11+7 strata and both absolutely integral quartics of input degree five.")
