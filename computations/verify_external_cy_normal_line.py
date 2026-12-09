#!/usr/bin/env python3
"""Exact normal-line and cubic certificates from an external CY four-tensor.

JSON supplies tensor (256 strings over Q(sqrt(-3))), normal_index, prime,
and beta_residue. No private source coefficients are retained. Checks
normalization to a central extension, its intrinsic cubic rotation, all
nonzero spectral support blocks, and a modular two-cut tangent/orbit bound.
All-degree AS and the geometric consequences are separate proof inputs.
"""
import argparse
from itertools import product
import json
from pathlib import Path
import sympy as sp
from verify_external_finite_window import linear_certificate


BETA = sp.I * sp.sqrt(3)
FIELD = sp.QQ.algebraic_field(BETA)
WORDS = list(product(range(4), repeat=4))
INDEX = {word: j for j, word in enumerate(WORDS)}


def exact(value):
    return FIELD.to_sympy(FIELD.from_sympy(sp.expand(value)))


def dm(matrix):
    return matrix.to_DM(domain=FIELD)


def null(matrix):
    return dm(matrix).nullspace().to_Matrix().T.applyfunc(exact)


def rowspace(matrix):
    reduced, pivots = dm(matrix).rref()
    return reduced.to_Matrix()[:len(pivots), :].applyfunc(exact)


def spectral_support(f, rotation, sign):
    """Diagonalize the cubic rotation over Q(q), q a primitive ninth root."""
    q = sp.Symbol('q')
    cyclotomic = sp.Poly(q**6 + q**3 + 1, q)

    def reduce(value):
        value = sp.cancel(sp.expand(value).subs(BETA, 2*q**3+1))
        numerator, denominator = sp.fraction(value)
        numerator = sp.Poly(numerator, q, domain=sp.QQ).rem(cyclotomic)
        denominator = sp.Poly(denominator, q, domain=sp.QQ).rem(cyclotomic)
        return (numerator * sp.invert(denominator, cyclotomic)).rem(cyclotomic).as_expr()

    D = rotation.applyfunc(reduce)
    eigenvalues = [reduce(q**(-sign+3*j)) for j in range(3)]
    rows = []
    for eigenvalue in eigenvalues:
        projector = ((sp.eye(3)+D/eigenvalue+D**2/eigenvalue**2)/3).applyfunc(reduce)
        row = next(projector[j, :] for j in range(3) if any(projector[j, :]))
        assert all(reduce(v) == 0 for v in row*D-eigenvalue*row)
        rows.append(row)
    change = sp.Matrix.vstack(*rows)
    assert reduce(change.det()) != 0
    coefficients = [reduce(v) for v in f]
    support = []
    for a, b, c in product(range(3), repeat=3):
        value = reduce(sum(change[a, i]*change[b, j]*change[c, k]*coefficients[9*i+3*j+k]
                           for i, j, k in product(range(3), repeat=3)))
        if value:
            support.append((a, b, c))
    expected = [word for word in product(range(3), repeat=3) if sum(word) % 3 == sign % 3]
    assert support == expected and len(support) == 9
    return [list(word) for word in support]


def certificate(data):
    values = [sp.sympify(value) for value in data['tensor']]
    assert len(values) == 256 and all(not v.free_symbols and not v.has(sp.Float) for v in values)
    w = sp.Matrix([exact(v) for v in values])
    z = data.get('normal_index', 2)
    assert z in range(4) and any(w)
    base = [j for j in range(4) if j != z]
    assert all(word.count(z) == 1 for word, value in zip(WORDS, w) if value)
    assert all(exact(w[j]+w[INDEX[word[1:]+word[:1]]]) == 0 for j, word in enumerate(WORDS))
    R = rowspace(w.reshape(16, 16).T)
    assert R.shape == (6, 16)
    left = [4*z+j for j in base]
    right = [4*j+z for j in base]
    mixed_rows = [j for j in range(6) if any(R[j, k] for k in left)]
    assert len(mixed_rows) == 3
    mixed = R[mixed_rows, :]
    mixed = (mixed[:, left].inv()*mixed).applyfunc(exact)
    sigma = -mixed[:, right]
    expected_mixed = sp.zeros(3, 16)
    for i, j in enumerate(base):
        expected_mixed[i, 4*z+j] = 1
        for k, h in enumerate(base):
            expected_mixed[i, 4*h+z] = -sigma[i, k]
    assert mixed == expected_mixed and exact(sigma.det()) != 0
    omega = (-1+BETA)/2
    sign = next(sign for sign in (1, -1)
                if (sigma**3-omega**sign*sp.eye(3)).applyfunc(exact) == sp.zeros(3))
    u = sp.Symbol('u')
    assert all(exact(v) == 0 for v in sp.Poly(sigma.charpoly(u).as_expr()-u**3+omega**sign, u).all_coeffs())
    # This normalizing automorphism fixes the entire highest line with multiplier1.
    cubic = sp.Matrix([w[INDEX[tuple(base[j] for j in word)+(z,)]]
                       for word in product(range(3), repeat=3)])
    assert all(exact(v) == 0 for v in sp.kronecker_product(sigma.T, sigma.T, sigma.T)*cubic-cubic)
    pure_rows = [j for j in range(6) if j not in mixed_rows]
    columns = [4*i+j for i, j in product(base, repeat=2)]
    Q = R[pure_rows, columns]
    Qnew = (Q*sp.kronecker_product(sp.eye(3), sigma)).applyfunc(exact)
    H = sp.eye(4)
    inverse = sigma.T.inv().applyfunc(exact)
    for i, j in product(range(3), repeat=2):
        H[base[i], base[j]] = inverse[i, j]
    assert rowspace(R*sp.kronecker_product(H, H).T) == R
    moved = R*sp.kronecker_product(sp.eye(4), H.inv()).T
    target = sp.zeros(6, 16)
    for n, column in enumerate(columns):
        target[:3, column] = Qnew[:, n]
    for i, j in enumerate(base):
        target[3+i, 4*z+j] = 1
        target[3+i, 4*j+z] = -1
    assert rowspace(moved) == rowspace(target)
    left = sp.kronecker_product(Qnew.T, sp.eye(3))
    right = sp.kronecker_product(sp.eye(3), Qnew.T)
    intersection = null(left.row_join(-right))
    assert intersection.shape == (18, 1)
    f = (left*intersection[:9, :]).applyfunc(exact)
    assert dm(f.reshape(3, 9)).rank() == 3
    equations, rhs = [], []
    for a, b, c in product(range(3), repeat=3):
        equations.append([f[9*b+3*c+m] if a == aa else 0 for aa, m in product(range(3), repeat=2)])
        rhs.append(f[9*a+3*b+c])
    A = sp.Matrix(equations)
    assert dm(A).rank() == 9
    augmented = dm(A.row_join(sp.Matrix(rhs))).rref()[0].to_Matrix()
    rotation = sp.Matrix(3, 3, augmented[:9, 9]).applyfunc(exact)
    assert all(exact(v) == 0 for v in A*sp.Matrix(list(rotation))-sp.Matrix(rhs))
    assert (rotation**3-omega**(-sign)*sp.eye(3)).applyfunc(exact) == sp.zeros(3)
    support = spectral_support(f, rotation, sign)
    prime, residue = data['prime'], data['beta_residue']
    assert (residue**2+3) % prime == 0
    residues = []
    for value in w:
        real, imag = sp.re(value), sp.im(value)/sp.sqrt(3)
        assert real.is_Rational and imag.is_Rational
        residues.append((int(sp.numer(real))*pow(int(sp.denom(real)), -1, prime)
                         +residue*int(sp.numer(imag))*pow(int(sp.denom(imag)), -1, prime)) % prime)
    ranks = linear_certificate({'prime': prime, 'tensor': residues})
    assert ranks['affine_tangent_dimension_upper_bound'] == ranks['affine_orbit_dimension_lower_bound'] == 60
    return {'result': 'PASS', 'field': 'Q(sqrt(-3))', 'sign': sign,
            'normal_operator_cubic_scalar': str(exact(omega**sign)),
            'normal_operator_preserves_top_with_multiplier_one': True,
            'exact_central_extension_after_right_twist': True,
            'cubic_intersection_dimension': 1,
            'cubic_rotation_characteristic_polynomial': str(sp.expand(rotation.charpoly(u).as_expr())),
            'cubic_spectral_support': support, 'linear_bounds': ranks,
            'scope': 'Exact algebraic comparisons and good-prime bounds; all-degree AS is a separate input.'}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path)
    args = parser.parse_args()
    print(json.dumps(certificate(json.loads(args.input.read_text())), indent=2))
