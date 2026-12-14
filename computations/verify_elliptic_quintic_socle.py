"""Elliptic quintic, central parameters and right socle over the Gaussian rationals."""
from itertools import product

import sympy as sp

from verify_elliptic_quintic_as import (
    ZERO, ONE, I, QQ_I, complex_rref, projection, frobenius, quartics, word_value,
)
from verify_quintic_determinants import relations


def exact_quotient(edges, cuts):
    dimensions = [1]
    arrows = []
    for degree in range(1, 13):
        rows = []
        width = 4*dimensions[-1]
        for length, rules in [(2, edges), (4, cuts)]:
            if length > degree:
                continue
            for rule, i in product(rules, range(dimensions[-length])):
                row = [ZERO]*width
                for word, scalar in rule.items():
                    vector = {i: ONE}
                    for step, b in enumerate(word[:-1], degree-length):
                        result = {}
                        for j, c in vector.items():
                            if c:
                                for k, coeff in enumerate(arrows[step][4*j+b]):
                                    if coeff:
                                        result[k] = result.get(k, ZERO)+c*coeff
                        vector = result
                    for k, coeff in vector.items():
                        z = 4*k+word[-1]
                        row[z] += scalar*coeff
                rows.append(row)
        step, free = projection(rows) if rows else (
            [[QQ_I(int(i == j)) for j in range(width)] for i in range(width)], range(width))
        action = [sum(step[i:i+4], []) for i in range(0, width, 4)]
        assert len(complex_rref(action)) == dimensions[-1]
        arrows.append(step)
        dimensions.append(len(free))
    return dimensions, arrows


def eigenvalues(top):
    """Four Fourier eigenlines, in the original point coordinates."""
    z = sp.Symbol("z")
    c = (1-2*sp.I)/5
    orbit = sp.Matrix.hstack(sp.Matrix([0, 0, 0, 1]), *[
        sp.Matrix([1+sp.I*c, x, y, x*y])
        for x, y in [(1, 1), (-1, sp.I), (-1, -sp.I), (1, -1)]])
    weights, = orbit.nullspace()
    assert all(weights)
    v = orbit*sp.Matrix([weights[j]*z**j for j in range(5)])
    # Original coordinates multiply these four entries by 1, r, s, r*s.
    # r^2=c and s^2=r(c-1). Even powers of s suffice.
    both = [0, 0]
    for letters, value in zip(product(range(4), repeat=4), top):
        if not value:
            continue
        u, w = sum(i % 2 for i in letters), sum(i//2 for i in letters)
        assert w % 2 == 0
        u += w//2
        term = QQ_I.to_sympy(value)*c**(u//2)*(c-1)**(w//2)*sp.prod(v[i] for i in letters)
        both[u % 2] += term
    phi = sp.Poly(1+z+z**2+z**3+z**4, z, domain=sp.QQ_I)
    a, b = [sp.Poly(f, z, domain=sp.QQ_I).rem(phi) for f in both]
    assert (a*a-b*b.mul_ground(c)).gcd(phi).degree() == 0


def main():
    assert __debug__
    a, _, _ = relations(1)
    diagonal = [ONE, -ONE, I, -I]
    root = [[QQ_I.from_sympy(a[k, h])*diagonal[k % 4] for k in range(16)] for h in range(6)]
    eigenvalues(frobenius(root))
    other = [[QQ_I.from_sympy(a[k, h])*[ONE, -ONE, -I, I][k % 4] for k in range(16)] for h in range(6)]
    eigenvalues(frobenius(other))
    edges = [{divmod(j, 4): c for j, c in enumerate(row) if c} for row in root]
    parameters = quartics(root)
    assert [s for s, _ in parameters] == [ONE, ONE, -ONE, I, -I]
    cuts = [v for s, v in parameters if s != I]
    dimensions, arrows = exact_quotient(edges, cuts)
    assert dimensions == [1, 4, 10, 20, 31, 40, 44, 40, 31, 20, 10, 4, 1]
    v, = [w for s, w in parameters if s == I]
    sq = [ZERO]*dimensions[8]
    for u, a in v.items():
        for w, b in v.items():
            sq = [x+a*b*y for x, y in zip(sq, word_value(arrows, u+w))]
    assert sq[1] == QQ_I(2, -2)
    print("PASS: Q(i) central cut, right socle through length 12, both rotations, four eigenlines and nonzero central square")


if __name__ == '__main__':
    main()
