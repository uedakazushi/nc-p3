"""Exact identities for the full nonsymmetric/noncommutative binary stratum.

All symbolic identities are over QQ. Nonvanishing assumptions in the
theorem are recorded explicitly; samples do not establish completeness.
"""

from functools import lru_cache
from itertools import combinations

import sympy as sp

from verify_fourfold_line_cubic_recognition import bracket, recognize_fourfold_lift, word


def binary_reducer(jordan=False):
    q = sp.symbols("q")

    @lru_cache(None)
    def reduce_word(w):
        for i in range(len(w) - 1):
            if w[i:i + 2] == (1, 0):
                terms = [((0, 1), 1), ((0, 0), 1)] if jordan else [((0, 1), q)]
                result = {}
                for pair, scalar in terms:
                    for key, value in reduce_word(w[:i] + pair + w[i + 2:]).items():
                        result[key] = result.get(key, 0) + scalar * value
                return {k: sp.expand(v) for k, v in result.items() if v != 0}
        return {w: sp.Integer(1)}

    def reduce_terms(terms):
        out = {}
        for w, scalar in terms:
            for key, value in reduce_word(tuple(w)).items():
                out[key] = out.get(key, 0) + scalar * value
        return sp.Matrix([sp.expand(out.get(w, 0))
                          for w in [(0, 0, 0), (0, 0, 1), (0, 1, 1), (1, 1, 1)]])

    return q, reduce_terms


def derivation_and_center(jordan=False):
    q, reduce = binary_reducer(jordan)
    A, B, C, D, E, F = sp.symbols("A B C D E F")
    derivations = [[((0, 0), A), ((0, 1), B), ((1, 1), C)],
                   [((0, 0), D), ((0, 1), E), ((1, 1), F)]]
    relation = [((1, 0), 1), ((0, 1), -1), ((0, 0), -1)] if jordan else [((1, 0), 1), ((0, 1), -q)]
    terms = []
    for (a, b), scalar in relation:
        terms += [(w + (b,), scalar * v) for w, v in derivations[a]]
        terms += [((a,) + w, scalar * v) for w, v in derivations[b]]
    value = reduce(terms)
    expected = sp.Matrix([E + 2*F - B - 2*C, 2*F - B - 2*C, -2*C, 0]) if jordan else sp.Matrix([
        (1-q)*D, q*(q-1)*A, q*(q-1)*F, (1-q)*C])
    assert sp.expand(value - expected).is_zero_matrix
    quadrics = [(0, 0), (0, 1), (1, 1)]
    center = sp.Matrix.hstack(*[reduce([(w + (0,), 1), ((0,) + w, -1)]).col_join(
        reduce([(w + (1,), 1), ((1,) + w, -1)])) for w in quadrics])
    for rows in combinations(range(8), 3):
        minor = sp.factor(center[list(rows), :].det())
        if minor != 0:
            break
    if jordan:
        assert not minor.free_symbols
    else:
        factors = sp.factor_list(minor)[1]
        assert all(sp.simplify(f.subs(q, 1)) == 0 or sp.simplify(f.subs(q, -1)) == 0
                   for f, exponent in factors)
    return minor


def display(a, b, aw, bw, az, bz):
    c = bracket(0, 1)
    return sp.Matrix.vstack(
        a*word(0, 0) + b*word(1, 1) + c,
        bracket(0, 2) + bw*c, bracket(1, 2) - aw*c,
        bracket(0, 3) + bz*c, bracket(1, 3) - az*c,
        bracket(3, 2) - (az*bw-bz*aw)*c,
    )


def main():
    a, b, aw, bw, az, bz = sp.symbols("a b aw bw az bz")
    r = display(a, b, aw, bw, az, bz)
    target = display(a, b, 0, 0, 0, 0)
    images = sp.eye(4)
    images[2, 0], images[2, 1] = -aw, -bw
    images[3, 0], images[3, 1] = -az, -bz
    moved = sp.expand(r * sp.kronecker_product(images, images))
    pivots = [1, 2, 6, 3, 7, 14]
    change = moved[:, pivots] * target[:, pivots].inv()
    assert (sp.expand(moved-change*target)).is_zero_matrix
    assert images.det() == 1 and sp.expand(change.det()) == 1
    print("PASS: universal four-parameter shear and relation transition, both determinants1")
    print("PASS: derivation equations and center minors:",
          "quantum", derivation_and_center(), "Jordan", derivation_and_center(True))

    p, r0, s, t, g = sp.symbols("p r0 s t g")
    basis = sp.Matrix([[p, r0], [s, t]])
    matrix = sp.Matrix([[a, g], [-g, b]])
    transformed = basis.T * matrix * basis
    symmetric = (transformed + transformed.T)/2
    skew = (transformed[0, 1] - transformed[1, 0])/2
    assert sp.expand(symmetric.det() - a*b*basis.det()**2) == 0
    assert sp.expand(skew - g*basis.det()) == 0
    q, kappa = sp.symbols("q kappa")
    assert sp.expand((q*q+1)*(1+kappa)-2*q*(1-kappa)
                     - (q+1)**2*kappa-(q-1)**2) == 0
    print("PASS: determinant-ratio congruence invariant and reciprocal quantum equation")

    for aa, bb in [(1, 0), (0, 2), (1, 2), (2, -3)]:
        candidate = display(aa, bb, 2, -1, 3, 4)
        result = recognize_fourfold_lift((candidate,), (0,))
        assert result["as_regular"] and result["cubic_dimensions"] == (20,)
    degenerate = recognize_fourfold_lift((display(1, -1, 2, -1, 3, 4),), (0,))
    assert not degenerate["as_regular"]
    print("PASS: both Jordan charts, quantum controls, and excluded determinant boundary")


if __name__ == "__main__":
    main()
