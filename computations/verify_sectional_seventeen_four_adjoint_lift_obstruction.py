"""Verify the three-quadratic factorization and an exact obstruction for one four-space."""

from itertools import combinations_with_replacement
from math import comb

import sympy as sp


x, y, z, k, u = sp.symbols("x y z k u")
coords = (x, y, z)
points = ((1, -3, 1), (57, 53, 53))
A, B = points
pairs = list(combinations_with_replacement(range(4), 2))
prime = 1009


def reciprocal(v):
    return sp.Matrix([v[1]*v[2], v[0]*v[2], v[0]*v[1]])


c1 = k*x*y-k*y*z+x*z
c2 = k*y*z+x*y-x*z
c3 = x*y-x*z-y*z
psi = sp.Matrix([x*c2*c3, y*c1*c3, z*c1*c2])
centres = sp.Matrix([[0, 1, 1], [1, 0, k], [1, 1, 0]])
first = centres.adjugate()
third = sp.Matrix.hstack(*[reciprocal(first[:, i]) for i in range(3)])
assert sp.factor(centres.det()) == k+1
assert sp.factor(third.det()) == -k*(k+1)**2
composite = reciprocal(third.adjugate()*reciprocal(first*reciprocal(coords)))
scales = (-k**2, -k, k)
assert all(sp.expand(a-d*x*y*z*(k+1)**4*b) == 0 for a, b, d in zip(composite, psi, scales))

psi = psi.subs(k, -3)
m = -53*x+y+56*z
secant = y-z
quintic = 5*psi[0]-5*psi[1]+8*psi[2]
other = -5*psi[0]-19*psi[1]
aux = -27*x**2*(y-z)+65*y**2*(z-x)+36*x*y*z
f = [m*quintic, m*other, secant*quintic, x**2*secant*aux]
g = [z*(3*x*x*z+24*x*y*y+x*y*z-24*y*y*z), y*z*(x+3*y)*(x-z),
     x*y*y*(x-z), 3*x**3*(y-z)+12*x*y*y*z-4*x*y*z*z-12*y*y*z*z]

param = {x: 1+sp.Rational(57, 53)*u, y: -3+u, z: 1+u}
tail = 1537*u**2+3098*u+1961
assert sp.expand(quintic.subs(param) + sp.Rational(2048,148877)*u**2*tail) == 0
assert sp.gcd(tail, tail.diff(u)) == 1 and sp.gcd(tail, f[3].subs(param)) == 1
assert f[3].diff(y).subs(dict(zip(coords, B))) != 0
assert all(entry != 0 for point in points
           for entry in psi.subs(dict(zip(coords, point))))
assert m.subs(dict(zip(coords, A))) == m.subs(dict(zip(coords, B))) == 0


def flags(degree, old):
    """Coefficient conditions at proper and specified infinitely-near centres."""
    exponents = [(i, j, degree-i-j) for i in range(degree+1) for j in range(degree-i+1)]
    monomials = [x**i*y**j*z**l for i,j,l in exponents]
    rows = []
    for first_var, second_var, direction, mult, near in [
        (1, 2, 1, 1 if old else 2, 1 if old else 2),
        (2, 0, 1, 2, 1 if old else 2), (0, 1, -3, 2, 1 if old else 2)
    ]:
        for order in range(mult):
            for index in range(order+1):
                rows.append([int(e[first_var] == index and e[second_var] == order-index)
                             for e in exponents])
        for i in range(near):
            for j in range(near-i):
                rows.append([
                    comb(e[first_var], j)*direction**(e[first_var]-j)
                    if e[first_var]+e[second_var] == mult+i and e[first_var] >= j else 0
                    for e in exponents
                ])
    value = lambda form, pt: form.subs(dict(zip(coords, pt)))
    rows.append([value(v, A) for v in monomials])
    if not old:
        rows.append([value(v.diff(x)+53*v.diff(y), A) for v in monomials])
        rows.append([value(v, B) for v in monomials])
        rows.append([value(v.diff(x), B) for v in monomials])
    return exponents, sp.Matrix(rows)


for degree, old, forms, dim in [(4, True, g, 4), (6, False, f, 6)]:
    exponents, matrix = flags(degree, old)
    basis = sp.Matrix([[sp.Poly(h, *coords).coeff_monomial(e) for e in exponents] for h in forms]).T
    assert len(exponents)-matrix.rank() == dim
    assert basis.rank() == 4 and matrix*basis == sp.zeros(matrix.rows, 4)


def rref(rows, modulus):
    rows = [[v % modulus for v in row] for row in rows]
    pivots = []
    for column in range(len(rows[0])):
        index = len(pivots)
        pivot = next((i for i in range(index, len(rows)) if rows[i][column]), None)
        if pivot is None:
            continue
        rows[index], rows[pivot] = rows[pivot], rows[index]
        inv = pow(rows[index][column], -1, modulus)
        rows[index] = [(v*inv) % modulus for v in rows[index]]
        for i, row in enumerate(rows):
            if i != index and row[column]:
                coeff = row[column]
                rows[i] = [(v-coeff*b) % modulus for v,b in zip(row, rows[index])]
        pivots.append(column)
    return rows, pivots


# A four-point fibre for the projection from v separates under the fourth coordinate.
special = {x:u, y:106*u-113, z:1}
fibre = sp.Poly(sp.cancel((other-quintic).subs(special)/(53*u-57)), u, modulus=prime)
den = sp.Poly(f[0].subs(special), u, modulus=prime)
assert fibre.degree() == 4 and fibre.gcd(fibre.diff()).degree() == 0 and den.gcd(fibre).degree() == 0
value = sp.Poly(f[3].subs(special),u,modulus=prime)*den.invert(fibre) % fibre
powers = [[int(((value**i) % fibre).nth(j)) for j in range(4)] for i in range(4)]
assert len(rref(powers,prime)[1]) == 4

# Column order is N_ij (i<=j), then X_a X_b (a<=b), both lexicographic.
terms = [sp.Poly(h, *coords).terms() for h in f+g]
rows = []
for x0 in range(2,10):
    for y0 in range(10,18):
        values = [sum(int(c)*pow(x0,i,prime)*pow(y0,j,prime)
                      for (i,j,_),c in pol) % prime for pol in terms]
        fs, gs = values[:4], values[4:]
        mon = [fs[i]*fs[j] % prime for i,j in pairs]
        for row in range(4):
            rows.append([v*(gs[j] if i == row else gs[i] if j == row else 0) % prime
                         for i,j in pairs for v in mon])
reduced, pivots = rref(rows, prime)
assert len(pivots) == 99
free = next(c for c in range(100) if c not in pivots)
candidate = [0]*100
candidate[free] = 1
for i,j in enumerate(pivots):
    candidate[j] = -reduced[i][free] % prime


def node_matrix(index):
    exponent = [0]*3
    exponent[index], exponent[(index+1)%3] = 4,2
    point = [int(sp.Poly(h, *coords).coeff_monomial(tuple(exponent))) for h in f]
    mon = [point[i]*point[j] % prime for i,j in pairs]
    matrix = [[0]*4 for _ in range(4)]
    for n,(i,j) in enumerate(pairs):
        matrix[i][j] = matrix[j][i] = sum(a*b for a,b in zip(candidate[10*n:10*n+10],mon)) % prime
    return point,matrix


mark, node = node_matrix(0)
assert mark == [-265,265,0,-27]
assert [[node[i][j] for j in range(2)] for i in range(2)] == [[168,915],[915,403]]
assert (node[0][0]*node[1][1]-node[0][1]**2) % prime == 346
assert all(len(rref(node_matrix(j)[1],prime)[1]) == 2 for j in range(3))
print("Verified quintic factorization, tangency, bases, separated fibre, graph rank 99/100, and three rank-two root tests.")
