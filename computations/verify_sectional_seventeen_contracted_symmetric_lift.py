"""Classify symmetric quadratic lifts of the preceding affine coefficient family."""
from functools import reduce
from itertools import combinations, combinations_with_replacement
from math import gcd as integer_gcd
from pathlib import Path
from runpy import run_path

from sympy import GF, Matrix, Poly, Rational, gcd, symbols

family = run_path(str(Path(__file__).with_name(
    "verify_sectional_seventeen_contracted_multiplication.py")))
forms, kernel = family["forms"], family["kernel"]
x, y, z, t = (family[name] for name in ("x", "y", "z", "t"))
columns = family["columns"]
pairs = list(combinations_with_replacement(range(4), 2))
kernels = [kernel, x*x*y, x*y*y, x*y*z]
products = columns([forms[i]*forms[j]*k for i, j in pairs for k in kernels], 11)


def symmetry(relations):
    return Matrix([[int(a == i)*relations[h, 4*v+j]
                    - int(a == j)*relations[h, 4*v+i]
                    for a in range(4) for h in range(relations.rows)]
                   for i, j in combinations(range(4), 2) for v in range(10)])


def minor(matrix):
    return matrix.to_DM().det().as_expr()


# Certify where a polynomial basis spans the entire space of row relations.
rref, _, _ = products.to_DM().rref_den()
relations = rref.nullspace_from_rref().to_Matrix()
for i in range(relations.rows):
    content = gcd(list(relations.row(i)))
    relations[i, :] = relations[i, :].applyfunc(lambda q: (q/content).cancel())
assert all(q.expand() == 0 for q in products*relations.T)
sample = products.subs(t, 2)
pivot_cols = sample.rref()[1]
pivot_rows = sample[:, pivot_cols].T.rref()[1]
base_minor = minor(products.extract(pivot_rows, pivot_cols))
basis_minor = minor(relations[:, [j for j in range(40) if j not in pivot_cols]])
bad_basis = Poly(base_minor*basis_minor, t).sqf_part().monic()
exception = 27*t**2+198*t+314
assert len(pivot_cols) == 36 and relations.rows == 4
assert bad_basis == Poly(t*(t+2)*(2*t+3)*(3*t+46)*exception, t).monic()

equations = symmetry(relations)
witnesses = []
for order in [list(range(60)), list(reversed(range(60)))]:
    pivots = equations[order, :].subs(t, 2).T.rref()[1]
    assert len(pivots) == 16
    witnesses.append(minor(equations[[order[i] for i in pivots], :]))
assert Poly(gcd(*witnesses), t).sqf_part().monic() == Poly(
    t*(t-1)*(3*t+46)*exception, t).monic()


def specialized_relations(value, field=None):
    matrix = products.subs(t, value).to_DM()
    if field is not None:
        matrix = matrix.convert_to(field)
    rows = matrix.nullspace().to_Matrix()
    equations = symmetry(rows).to_DM()
    if field is not None:
        equations = equations.convert_to(field)
    return rows, equations.nullspace().to_Matrix()


for value in [-2, Rational(-3, 2)]:
    assert specialized_relations(value)[1].rows == 0
# A nonzero maximal minor mod (107,t-18) cannot vanish on this irreducible
# quadratic in characteristic zero. This test uses the original row equations.
assert Poly(exception, t).is_irreducible and exception.subs(t, 18) % 107 == 0
assert specialized_relations(18, GF(107))[1].rows == 0
rows, lifts = specialized_relations(1)
assert lifts.rows == 1
matrix_rows = Matrix(4, rows.rows, list(lifts.row(0)))*rows
coeff = Matrix([[matrix_rows[i, 4*v+j] for i, j in pairs] for v in range(10)])
scale = reduce(integer_gcd, (int(q) for q in coeff), 0)
coeff = coeff.applyfunc(lambda q: q//abs(scale))
assert coeff.to_DM().rank() == 10

X = symbols("X0:4")
entries = list(Matrix([[X[i]*X[j] for i, j in pairs]])*coeff)
N = Matrix(4, 4, lambda i, j: entries[pairs.index(tuple(sorted((i, j))))])
point = {x: 1, y: 1, z: 1, t: 1}
assert N.subs(dict(zip(X, [f.subs(point) for f in forms]))).rank() == 3
octic = Poly(N.det(method="domain-ge"), *X)
_, factors = octic.factor_list()
assert octic.total_degree() == 8 and [(p.total_degree(), e) for p, e in factors] == [(8, 1)]

# Degree-ten multiples of the symmetric 2 by 2 minors. Compute a lower
# rank bound over Q by row reduction modulo the good prime 101.
prime = 101
mod_entries = [Poly(q, *X, modulus=prime) for q in entries]


def entry(i, j):
    return mod_entries[pairs.index(tuple(sorted((i, j))))]


def monomials(degree):
    return [tuple(word.count(i) for i in range(4))
            for word in combinations_with_replacement(range(4), degree)]


cols = {m: i for i, m in enumerate(monomials(10))}
pivots = {}
multipliers = monomials(6)
two_indices = list(combinations(range(4), 2))
for (i, j), (k, l) in combinations_with_replacement(two_indices, 2):
    terms = (entry(i, k)*entry(j, l)-entry(i, l)*entry(j, k)).terms()
    for m in multipliers:
        row = {cols[tuple(a+b for a, b in zip(e, m))]: int(c) % prime
               for e, c in terms if c}
        while row:
            p = min(row)
            if p not in pivots:
                inv = pow(row[p], -1, prime)
                pivots[p] = {j0: v*inv % prime for j0, v in row.items()}
                break
            lead = row[p]
            for j0, v in pivots[p].items():
                value = (row.get(j0, 0)-lead*v) % prime
                if value:
                    row[j0] = value
                else:
                    row.pop(j0, None)
assert len(cols) == 286 and len(pivots) == 276
print("Only t=1 passes multiplication and ambient symmetry; its integral octic has at most ten rank-one points.")

# Coalescing the two alpha points gives the fibre-direction satellite case.
change = (z-x)**2-(z-x)*(z-2*x)
sat_forms = [forms[0]+x**2*change, *forms[1:]]
sat_kernel = [kernel+x*change, *kernels[1:]]
sat = columns([sat_forms[i].subs(t, 2)*sat_forms[j].subs(t, 2)*k
               for i, j in pairs for k in sat_kernel], 11)
sat_rows = sat.to_DM().nullspace().to_Matrix()
assert sat_rows.rows == 4 and symmetry(sat_rows).to_DM().rank() == 16
