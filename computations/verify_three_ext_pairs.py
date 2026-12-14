"""Three double Ext pairs, reduced finite AS windows of least periods one and two over Q."""
from itertools import combinations, permutations, product

import sympy as sp

from finite_rank_recognition import reflection_ranks

K = (1, 2, -3)
C = tuple(sp.Rational(1, k) for k in K)
D = tuple(c / i for i, c in enumerate(C, 1))


def tensor():
    v = sp.eye(4).columnspace()
    t = v.pop()
    v.append(-sum(v, sp.zeros(4, 1)))
    w = sp.zeros(256, 1)
    for i in range(3):
        w += (i+1)*sp.kronecker_product(*([v[i]]*4))
    for i in range(4):
        w += sp.kronecker_product(*(t if j == i else v[3] for j in range(4)))
    for pair in combinations(range(4), 2):
        last = {(0, 2): -1, (1, 3): 1}.get(pair, 0)
        for u, c in zip(v, (*C, last), strict=True):
            w += c*sp.kronecker_product(*(t if j in pair else u for j in range(4)))
    w += sum(c*d for c, d in zip(C, D, strict=True))*sp.kronecker_product(*([t]*4))
    return w.reshape(16, 16)


def edge():
    x = sp.Matrix(sp.symbols('x1 x2 x3 s'))
    y = sp.Matrix(sp.symbols('y1 y2 y3 t'))
    u, v = sum(x[:3]), sum(y[:3])
    q = [x[i]*y[i]+D[i]*x[3]*y[3] for i in range(3)]
    r = [C[i]*(x[i]*y[3]+x[3]*y[i])-u*v+u*y[3] for i in range(3)]
    return sp.Matrix(q+r).jacobian(x).reshape(24, 1).jacobian(y).reshape(6, 16)


def check_window():
    w, m = tensor(), edge()
    assert w.rank() == m.rank() == m.col_join(w).rank() == 6
    for i, j, k, l in product(range(4), repeat=4):
        assert w[4*i+j, 4*k+l] == w[4*k+j, 4*i+l] == w[4*i+l, 4*k+j]
    opposite = sp.Matrix(16, 16, lambda i, j: w[4*(i//4)+j//4, 4*(i%4)+j%4])
    assert opposite.rank() == 8
    rays = sp.eye(4).columnspace()[:3]+[sp.zeros(4, 1)]
    for i, j in combinations(range(4), 2):
        k, l = sorted(set(range(4)) - {i, j})
        p = sp.kronecker_product(rays[i]-rays[j], rays[k]-rays[l])
        assert (m*p).is_zero_matrix and (p.T*opposite).is_zero_matrix
    assert reflection_ranks(w) == (0, 0)
    print("PASS: two axes, ranks 6 and 8, three disjoint vanishing pairs, forms (0,0)")


def check_affine():
    p = sp.symbols('p')
    lam = -p**2-p
    total = sp.zeros(1)
    for k, d in zip(K, D, strict=True):
        # Column convention on the quadratic algebra, ordered basis 1,x_i.
        mult = sp.Matrix([[0, d], [1, k*lam]])
        total = (sp.kronecker_product(total, sp.eye(2))
                 + sp.kronecker_product(sp.eye(total.rows), mult))
    relations = total-p*sp.eye(8)
    norm = sp.Poly(relations.det(method="domain-ge"), p, domain=sp.QQ).monic()
    assert norm.degree() == 14 and norm.gcd(norm.diff()).degree() == 0

    def mod(f):
        return sp.Poly(f, p, domain=sp.QQ).rem(norm)

    # Recover values via a left null vector and recheck the defining relations.
    values = relations.T.to_DM().adjugate().to_Matrix()[:, 0]
    inv = mod(values[0]).invert(norm)
    x = [(mod(values[i])*inv).rem(norm) for i in (4, 2, 1)]
    y = [mod(k*lam)-xi for k, xi in zip(K, x, strict=True)]
    assert sum(x) == mod(p) and sum(y) == mod(-p)
    for xi, yi, d in zip(x, y, D, strict=True):
        assert (xi*yi).rem(norm) == mod(-d)
    print("PASS: square-free norm of degree 14 and affine coordinates over Q[p]/(norm)")

    def trace(f):
        return (norm.diff()*f).rem(norm).nth(13)

    def moment(points):
        centered = [14*v-trace(v) for v in points+[-sum(points)]]
        assert trace(centered[0]**3) != 0
        return sp.Matrix(4, 4, lambda i, j: trace(centered[i]*centered[j]))

    left, right = moment(x), moment(y)
    for a, b in ((left, right), (left, left), (right, right)):
        assert a[0, 0] != 0
        for perm in permutations(range(4)):
            changed = b.extract(perm, perm)
            assert (a*changed[0, 0] == changed*a[0, 0]) == (a is b and perm == tuple(range(4)))
    print("PASS: all 24 linear parts up to scale, no exchange, trivial projective stabilizers")


def check_period_one():
    # Form a second Gram tensor using sum(X)=s and sum(Y)=-t.
    k = (1, 2, 3, -6)
    c = [sp.Rational(1, i) for i in k]
    a = (1, 2, 3, 4)
    d = [v/u for v, u in zip(c, a, strict=True)]
    u = sp.eye(4).columnspace()
    t = u.pop()
    x = u+[t-sum(u, sp.zeros(4, 1))]
    y = u+[-t-sum(u, sp.zeros(4, 1))]
    kron = sp.kronecker_product
    p = sp.Matrix.hstack(*(kron(i, j)+b*kron(t, t)
                           for i, j, b in zip(x, y, d, strict=True)))
    r = sp.Matrix.hstack(*(kron(i, t)+kron(t, j) for i, j in zip(x, y, strict=True)))
    w = p*sp.diag(*a)*p.T+r*sp.diag(*c)*r.T
    q = sp.Matrix.hstack(*(sp.Matrix(v) for v in sp.Matrix([k]).nullspace()))
    m = p.row_join(r*q)
    assert w.rank() == m.rank() == w.row_join(m).rank() == 6
    assert sp.Matrix(16, 16, lambda i, j: w[4*(i//4)+j//4, 4*(i%4)+j%4]).rank() == 8
    for i, j, h, l in product(range(4), repeat=4):
        value = w[4*i+j, 4*h+l]
        assert value == w[4*h+j, 4*i+l] == w[4*i+l, 4*h+j]
        assert value == (-1)**((i, j, h, l).count(3))*w[4*j+h, 4*l+i]
    variables = sp.symbols("z0:6")
    form = (sp.Matrix.hstack(*w.columnspace())*sp.Matrix(variables)).reshape(4, 4)
    pairs = list(combinations(range(4), 2))
    minors = [form.extract(i, j).det() for i, j in product(pairs, repeat=2)]
    assert sp.groebner(minors, *variables, domain=sp.QQ, order="grevlex").is_zero_dimensional
    z = sp.symbols("z")
    total = sp.zeros(1)
    for i, b in zip(k, d, strict=True):
        total = kron(total, sp.eye(2))+kron(sp.eye(total.rows), sp.Matrix([[0, b], [1, i*z]]))
    norm = sp.Poly((total-sp.eye(16)).det(method="domain-ge"), z, domain=sp.QQ)
    assert norm.degree() == 14 and norm.gcd(norm.diff()).degree() == 0
    assert reflection_ranks(w) == (0, 0)
    print("PASS: least period one, no pure relations, ranks 6 and 8, square-free norm 14")


if __name__ == '__main__':
    check_window()
    check_affine()
    check_period_one()
