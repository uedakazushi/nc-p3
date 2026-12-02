"""Exact minor-membership helpers for residual-root source support.

2026-12-03 / v1.  Every returned polynomial is an actual original minor;
only proportional duplicates are omitted.  In particular no parameter
content is divided out of the representative used for a certificate.
The coefficient solve checks an identity in an exact rational function
field and returns its common denominator.  A uniform-family caller must
verify that denominator is a unit on its stated chart, or cover its zero
fibres separately.  Algebraic coefficient fields are supported explicitly.
"""
from __future__ import annotations

from itertools import combinations, combinations_with_replacement
import sympy as s
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring


def mixed_minors_ring(L, N, substitution, remaining, parameters, *, ground=s.QQ):
    """Return the 2-linear/1-quadratic minors in an exact polynomial ring."""
    field = ground.frac_field(*parameters)
    result_ring, *_ = ring(remaining, field)
    linear = [[result_ring.from_expr(s.cancel(value)) for value in row]
              for row in L.subs(substitution, simultaneous=True).tolist()]
    quadratic = [[result_ring.from_expr(s.cancel(value)) for value in row]
                 for row in N.subs(substitution, simultaneous=True).tolist()]
    representatives = {}
    for x, y, z in combinations(range(4), 3):
        for u, v in combinations(range(4), 2):
            xy = linear[x][u] * linear[y][v] - linear[x][v] * linear[y][u]
            xz = linear[x][u] * linear[z][v] - linear[x][v] * linear[z][u]
            yz = linear[y][u] * linear[z][v] - linear[y][v] * linear[z][u]
            for q in range(len(quadratic[0])):
                polynomial = (xy * quadratic[z][q] - xz * quadratic[y][q]
                              + yz * quadratic[x][q])
                if polynomial:
                    # Monic form is a key only.  Retain the unscaled minor.
                    key = tuple(sorted(polynomial.monic().items()))
                    representatives.setdefault(key, polynomial)
    return result_ring, list(representatives.values())


def homogeneous_membership(polynomials, target, result_ring, remaining, degree):
    """Check a constant-coefficient combination and return (denominator, coefficients)."""
    field = result_ring.domain
    monomials = [tuple(indices.count(i) for i in range(len(remaining)))
                 for indices in combinations_with_replacement(range(len(remaining)), degree)]
    target = result_ring.from_expr(s.cancel(target))
    assert all(sum(exponents) == degree for exponents in target)
    assert all(sum(exponents) == degree
               for polynomial in polynomials for exponents in polynomial)
    rows = [[polynomial.get(monomial, field.zero) for polynomial in polynomials]
            + [target.get(monomial, field.zero)] for monomial in monomials]
    matrix = DomainMatrix(rows, (len(rows), len(polynomials) + 1), field)
    reduced, pivots = matrix.rref()
    assert len(polynomials) not in pivots
    rows = reduced.to_list()
    coefficients = [field.zero] * len(polynomials)
    for i, column in enumerate(pivots):
        coefficients[column] = rows[i][-1]
    difference = sum((polynomial * coefficient for polynomial, coefficient
                      in zip(polynomials, coefficients)), result_ring.zero) - target
    # SymPy's unnormalised algebraic fraction coefficients may represent zero
    # without comparing equal to its canonical zero.  Algebraic cancellation
    # in the declared exact extension checks the same identity in that case.
    if field.domain.is_AlgebraicField:
        assert s.cancel(difference.as_expr(), extension=list(field.domain.orig_ext)) == 0
    else:
        assert difference == result_ring.zero
    denominator = field.one.denom
    for coefficient in coefficients:
        denominator = denominator.lcm(coefficient.denom)
    return s.factor(denominator.as_expr()), coefficients


def cubic_support_memberships(L, variables, parameters, targets, *, ground=s.QQ,
                              column_order=None):
    """Certify cubic targets by the sixteen original 3-minors of L."""
    field = ground.frac_field(*parameters)
    result_ring, *_ = ring(variables, field)
    polynomials = [result_ring.from_expr(s.expand(L.extract(rows, columns).det()))
                   for rows in combinations(range(4), 3)
                   for columns in combinations(range(4), 3)]
    if column_order is not None:
        assert sorted(column_order) == list(range(16))
        polynomials = [polynomials[i] for i in column_order]
    return [homogeneous_membership(polynomials, target, result_ring, variables, 3)[0]
            for target in targets]


def assert_denominator_supported(denominator, allowed, parameters, *, ground=s.QQ):
    """Check that each nonconstant denominator factor divides the allowed product."""
    options = {} if ground == s.QQ else {'extension': list(ground.orig_ext)}
    for factor, _ in s.factor_list(denominator, *parameters, **options)[1]:
        remainder = s.Poly(allowed, *parameters, domain=ground).rem(
            s.Poly(factor, *parameters, domain=ground))
        assert remainder.is_zero, (denominator, factor, allowed)
