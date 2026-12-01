#!/usr/bin/env python3
"""Exact certificates for genus_two_pencil_examples.tex (2026-12-01).

This checks rational-function products, finite conductor evaluations, and the
determinant polynomial.  It does not assert a lift to an nc-p3 regular window.
Requires SymPy.  No floating-point arithmetic or output files are used.
"""

import sympy as sp
from sympy import QQ
from sympy.polys.matrices import DomainMatrix


x, y, lam = sp.symbols("x y lam")
a = sp.sqrt(3)
number_field = QQ.algebraic_field(a)
parameter_ring = number_field.poly_ring(lam)
F = sp.prod(x - j for j in range(5)) + 1
GA = (x - 2) * (x - 3) * (x - 4) * ((3 + a) * x - a) / 6
GB = x * (x - 1) * (x - 4) * ((3 + a) * x - 9 - 2 * a) / 6
JA = (x - 2) * (x - 3) * (x - 4) * (2 * x + 1) / 6
JB = x * (x - 1) * (x - 4) * (7 - 2 * x) / 6


def same(left, right):
    """Equality in Q(sqrt(3)), or in its polynomial ring in lam."""
    return parameter_ring.from_sympy(sp.expand(left - right)) == 0


def conductor_values(numerator):
    # At p_i=(i,1), the coefficient in the frame 1/(x-i) is
    # numerator(i)/y'(i)=2*numerator(i)/F'(i).
    return [sp.simplify(2 * numerator.subs(x, i) / sp.diff(F, x).subs(x, i))
            for i in range(4)]


def product_matrix(input_numerators, kernel_numerators):
    # Every section is written with denominator y-1; products have common
    # denominator (y-1)^2.  Reduced numerators are unique in k[x]+y*k[x].
    relation = sp.Poly(y * y - F, y)
    columns = []
    for input_numerator in input_numerators:
        for kernel_numerator in kernel_numerators:
            product = sp.Poly(sp.expand(input_numerator * kernel_numerator), y)
            reduced = sp.expand(sp.rem(product, relation).as_expr())
            columns.append([reduced.coeff(y, k).coeff(x, j)
                            for k in range(2) for j in range(11)])
    return sp.Matrix.hstack(*(sp.Matrix(column) for column in columns))


assert sp.gcd(F, sp.diff(F, x)) == 1
assert sp.gcd(F, F.subs(x, -x)) == 1
assert sp.expand(JA + JB - (x - 4)) == 0
assert [sp.diff(F, x).subs(x, i) / 2 for i in range(4)] == [12, -3, 2, -3]

uP = [1 / a, sp.Integer(1), sp.Integer(1), 1 / a]
uH = [sp.Rational(-1, 3), sp.Integer(1), sp.Integer(-1), sp.Rational(1, 3)]
uOmega = list(map(sp.Integer, [1, -1, 1, -1]))
assert all(same(uP[i] ** 2 / (uH[i] * uOmega[i]), -1) for i in range(4))
assert all(same(v, w) for v, w in zip(conductor_values(GA), [1 / a, 1, 0, 0]))
assert all(same(v, w) for v, w in zip(conductor_values(GB), [0, 0, 1, 1 / a]))
assert all(same(v, w) for v, w in zip(conductor_values(JA), [uH[0], uH[1], 0, 0]))
assert all(same(v, w) for v, w in zip(conductor_values(JB), [0, 0, uH[2], uH[3]]))

# The A-module span of 1,x^2 is all Q: the two generators separate each pair.
eA = sp.Matrix([1, 1, 0, 0])
eB = sp.Matrix([0, 0, 1, 1])
x2A = sp.Matrix([0, 1, 0, 0])
x2B = sp.Matrix([0, 0, 4, 9])
assert sp.Matrix.hstack(eA, eB, x2A, x2B).det() != 0

kernel_numerators = [y - 1, x * (y - 1), GA, GB]
input_numerators = [y - 1, x * x * (y - 1), JA + lam * JB]
full_matrix = product_matrix(input_numerators, kernel_numerators)
rows = list(range(9)) + [11, 12, 13]
matrix = full_matrix[rows, :]
domain_matrix = DomainMatrix.from_Matrix(matrix).convert_to(parameter_ring)
determinant = parameter_ring.to_sympy(domain_matrix.det())
quadratic = lam ** 2 + (10 + 3 * a) * lam - 5
expected = -(35840 + 22528 * a) * lam * quadratic / 9
assert same(determinant, expected)
assert same(determinant.subs(lam, 1), -(139264 + 80896 * a) / 3)
assert not same(determinant.subs(lam, 1), 0)
assert sp.Poly(quadratic, lam, extension=a).gcd(
    sp.Poly(sp.diff(quadratic, lam), lam, extension=a)).degree() == 0
assert quadratic.subs(lam, 0) == -5
assert sp.Poly(GA, x, extension=a).degree() == 4
assert not same(sp.Poly(GA, x, extension=a).LC(), 0)

# The separate simple singular example has the stated one-dimensional kernel.
GA0 = -(x - 2) * (x - 3) * (x - 4) / 2
GB0 = -x * (x - 1) * (x - 4) / 2
simple_matrix = product_matrix(
    [y - 1, x * x * (y - 1), GA0 + GB0],
    [y - 1, x * (y - 1), GA0, GB0],
)
simple_kernel = sp.zeros(12, 1)
simple_kernel[2] = simple_kernel[3] = -1
simple_kernel[8] = 1
assert simple_matrix * simple_kernel == sp.zeros(22, 1)
assert DomainMatrix.from_Matrix(simple_matrix).convert_to(QQ).rank() == 11
assert sp.degree(GA0, x) == sp.degree(GB0, x) == 3

print("PASS: squarefree genus-two equation and unique quadratic intermediate-field criterion")
print("PASS: conductor units, duality compatibility, and A-module generation of Q")
print("PASS: fixed basepoint-free P; determinant = constant * lambda * quadratic")
print("quadratic:", quadratic)
print("PASS: two nonzero simple singular values; rank 11 at each")
print("PASS: separate simple rank-11 example; its kernel bundle has a basepoint at infinity")
