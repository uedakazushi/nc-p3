"""Check the five-coordinate linear syzygies of the rational chart over the rationals."""
import sympy as sp
from itertools import combinations

x, y, z = sp.symbols("x y z")
variables = (x, y, z)
A = {x: 1, y: -3, z: 1}
c1 = -3*x*y+3*y*z+x*z
c2 = -3*y*z+x*y-x*z
c3 = x*y-x*z-y*z
psi = (x*c2*c3, y*c1*c3, z*c1*c2)
m = -53*x+y+56*z
n = 5*psi[0]-5*psi[1]+8*psi[2]
m_prime = y-z
n_prime = -5*psi[0]-19*psi[1]
q = x**2*m_prime*(-27*x**2*m_prime+65*y**2*(z-x)+36*x*y*z)
f = (m*n, m*n_prime, m_prime*n, q, m_prime*n_prime)
g = (
    z*(3*x*x*z+24*x*y*y+x*y*z-24*y*y*z),
    y*z*(x+3*y)*(x-z),
    x*y*y*(x-z),
    3*x**3*(y-z)+12*x*y*y*z-4*x*y*z*z-12*y*y*z*z,
)


def coefficients(forms):
    polys = [sp.Poly(h, *variables, domain=sp.QQ) for h in forms]
    monomials = sorted(set().union(*(f.monoms() for f in polys)))
    return sp.Matrix([[f.coeff_monomial(m) for f in polys] for m in monomials])


def lift(forms, target):
    mat = coefficients([*forms, target])
    solution, parameters = mat[:, :-1].gauss_jordan_solve(mat[:, -1])
    assert not parameters.rows
    return tuple(solution)


def remainder(form, by):
    return sp.reduced(form, [by], *variables, domain=sp.QQ)[1]


def pairing(coeff, sections):
    return sp.expand(sum(a*b for a, b in zip(coeff, sections)))


# Recover the three old hyperplanes on the two axes. In the first plane
# the old basis restricted to m contains the common linear factor x-z.
on_m = {y: 53*x-56*z}
a = lift([h.subs(on_m) for h in g], sp.cancel(n.subs(on_m)/(x-z)))
a_form = pairing(a, g)
b = lift([remainder(f[1]*h, n) for h in g], -remainder(q*a_form, n))
c = lift([h.subs(on_m) for h in g], sp.cancel(-q.subs(on_m)/(m_prime.subs(on_m)*(x-z))))
D = sp.cancel((q*a_form+f[1]*pairing(b, g)+f[2]*pairing(c, g))/f[0])
assert sp.denom(D).is_number and D.subs(A) != 0
extended = (*g, D)
# In each relation the input coefficient is the outer index and the old
# coordinate is the inner index. The fifth old coordinate is D.
multiplication = coefficients([s*t for s in f for t in extended])
kernel_basis = sp.Matrix.hstack(*multiplication.nullspace())
projection = kernel_basis[[5*i+4 for i in range(5)], :]
assert (kernel_basis.cols, projection.rank()) == (5, 4)
assert not any(projection.row(4))
assert multiplication[:, [5*i+j for i in (0, 1, 2, 4) for j in range(5)]].rank() == 19
direction = kernel_basis * projection.nullspace()[0]
square_coefficients = sp.Matrix([[0]*4, b, c, a, [0]*4])
rows = []
for i in range(4):
    solution, free = projection.gauss_jordan_solve(square_coefficients[:, i])
    rows.append(kernel_basis * solution.subs(dict.fromkeys(free, 0)))

equations = []
rhs = []
for i in range(5):
    for j, k in combinations(range(4), 2):
        relation = [0]*4
        relation[j] = direction[5*i+k]
        relation[k] = -direction[5*i+j]
        equations.append(relation)
        rhs.append(rows[k][5*i+j] - rows[j][5*i+k])
constraints = sp.Matrix(equations)
rhs = sp.Matrix(rhs)
assert constraints.shape == (30, 4)
assert constraints.rank() == constraints.row_join(rhs).rank() == 4
corrections = constraints.gauss_jordan_solve(rhs)[0]
rows = [row + value*direction for row, value in zip(rows, corrections)]
blocks = [sp.Matrix(4, 4, lambda j, k: rows[j][5*i+k]) for i in range(5)]
assert all(block == block.T for block in blocks)
assert blocks[4].rank() == 3


def matrix_at(mark):
    """Recover the four-dimensional matrix by undoing the augmentation."""
    vector = square_coefficients[:4, :].T * mark
    linear = sum((mark[i]*blocks[i] for i in range(4)), sp.zeros(4))
    return vector*vector.T + mark[1]*mark[2]*blocks[4] + mark[0]*linear


node_ranks = []
for i in range(3):
    monomial = [0]*3
    monomial[i] = 4
    monomial[(i+1) % 3] = 2
    mark = sp.Matrix([sp.Poly(form, *variables).coeff_monomial(tuple(monomial))
                      for form in f[:4]])
    node_ranks.append(matrix_at(mark).rank())
assert node_ranks == [2, 2, 2]
assert all(form.subs(A) == 0 for form in g)
print("Over QQ, product ranks 19 and 20, relation dimension 5, projection rank 4.")
print("Symmetry ranks 4 and 4, residual matrix rank 3, node ranks", node_ranks)
line_mark = sp.Matrix([form.subs({x: 0, y: 1, z: 1}) for form in f[:4]])
assert matrix_at(line_mark).rank() == 1
print("The exterior value of the compulsory line has rank 1.")
