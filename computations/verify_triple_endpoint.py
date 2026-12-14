"""The common nodal limit and its positive slice. Q(i) and Q(i,sqrt(2))."""
from itertools import product
from sympy import (I, Matrix, ZZ, conjugate, diag, eye, expand, kronecker_product,
                   simplify, sqrt, zeros, cancel)
from sympy.matrices.normalforms import smith_normal_form
from verify_triple_closed import aligned, a, b, q, D

WORDS = list(product(D, repeat=4))
weight = [1, 0, 0, -1]


def shift(i):
    return Matrix(4, 4, lambda j, k: int(j == k ^ i))


def tensor(A, B):
    return Matrix(16, 16, lambda i, j: simplify(aligned(i//4, i % 4, j//4, j % 4))
                  .subs({a: A, b: B}, simultaneous=True))


def change(w, e, f):
    k = kronecker_product(e, f)
    return (k*w*k.T).applyfunc(expand)


E = diag(1, Matrix([[1, -1], [1, 1]]), 1)*Matrix(
    [[1, I, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1], [1, -I, 0, 0]])
F = diag(1, Matrix([[1, I], [1, -I]]), 1)*Matrix(
    [[0, 0, 1, 1], [1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, -1]])
G, J = diag(I, 1, -1, -I), diag(1, I, -I, -1)
W = change(tensor(0, 1), E, F)


def cols(A):
    return Matrix.hstack(*(x.reshape(256, 1) for x in A))


def orbit(m):
    out = []
    for p, x, y in product(range(2), D, D):
        if weight[x]-weight[y] != m:
            continue
        e = zeros(4)
        e[x, y] = 1
        v = kronecker_product(e, eye(4)) if not p else kronecker_product(eye(4), e)
        out.append(v*W+W*v.T)
    return out


def frames():
    c = diag(1, -1, 1, -1)
    A, B = diag(*q)*shift(1), shift(1)*diag(*q)
    H = diag(eye(2), Matrix([[0, 1], [1, 0]]))
    e0, f0 = H*diag(1, 1, I, -I), H*diag(1, 1, -1, 1)
    w = tensor(a, b)
    wc = w.applyfunc(lambda r: conjugate(r).xreplace({conjugate(a): a, conjugate(b): b}))
    assert (change(w, e0, f0)-wc).applyfunc(cancel) == zeros(16)
    assert e0*A*c == -(A*c).inv()*e0 and f0*B*c == -(B*c).inv()*f0
    assert E*A*c == G*E and F*B*c == J*F
    assert E*c == shift(3)*E and F*c == shift(3)*F
    assert change(W, G, J) == -W
    assert change(W, shift(3), shift(3)) == -W
    z = (1+I)/sqrt(2)
    L, M = diag(z, -z, -1, 1), diag(-z, -z, 1, 1)
    perm = Matrix(16, 16, lambda i, j: int(i == 4*(j % 4)+j//4))
    assert (change(tensor(1, 0), L, M)-perm*tensor(0, 1)*perm).applyfunc(simplify) == zeros(16)
    assert (E*M*B*c+G.inv()*E*M).applyfunc(simplify) == zeros(4)
    assert (F*L*A*c-J.inv()*F*L).applyfunc(simplify) == zeros(4)
    h = I/sqrt(2)
    e, f = diag(1, I, h, I*h), diag(I, 1, I*h, h)
    assert (F*shift(2)*e-diag(1, h, h, 1)*E).applyfunc(simplify) == zeros(4)
    assert (E*shift(2)*f-diag(I*h, I, I, I*h)*F).applyfunc(simplify) == zeros(4)


def stabilizer():
    assert cols(sum((orbit(j) for j in range(-2, 3)), [])).rank() == 30
    supp = [(x, y, z, u) for x, y, z, u in WORDS if W[4*x+y, 4*z+u]]
    assert all(sum(weight[j] for j in w) == 0 for w in supp)
    assert [w for w in supp if all(j in [1, 2] for j in w)] == [(1, 2, 1, 2), (2, 1, 2, 1)]
    D0 = Matrix([[int(x == i)+int(z == i) for i in D]
                 + [int(y == i)+int(u == i) for i in D] for x, y, z, u in supp])
    assert list(map(abs, smith_normal_form(D0, domain=ZZ).diagonal())) == [1]*4+[2, 2, 0, 0]
    U = diag(-1, Matrix([[0, -I], [I, 0]]), 1)
    V = diag(1, Matrix([[0, 1], [1, 0]]), 1)
    s = diag(-1, 1, 1, -1)
    assert change(W, U, V) == W
    assert G**2 == s and J**2 == -s
    assert U*G*U == -s*G and V*J*V == -s*J


def tang(m):
    A = []
    for x, y, z, u in WORDS:
        if x > z or y > u or sum(weight[i] for i in [x, y, z, u]) != m:
            continue
        v = zeros(16)
        for X, Z in [(x, z), (z, x)]:
            for Y, U in [(y, u), (u, y)]:
                v[4*X+Y, 4*Z+U] = 1
        A.append(v)
    assert W == W.T and W.rank() == 6
    K = Matrix.hstack(*W.nullspace())
    L = Matrix.hstack(*[(K.T*v*K).reshape(100, 1) for v in A])
    return [(cols(A)*n).reshape(16, 16).applyfunc(expand) for n in L.nullspace()]


def positive():
    assert not tang(4)
    O = orbit(2)
    B = tang(2)
    assert len(B) == 5 and cols(O).rank() == 2
    assert cols([v-change(v, G, J) for v in B]+O).rank() == 3
    family = change(tensor(a, 1), E, F)
    direction = zeros(16)
    for x, y, z, u in WORDS:
        m = sum(weight[j] for j in [x, y, z, u])
        r, c = 4*x+y, 4*z+u
        if m > 0 and family[r, c]:
            assert m == 2 and W[r, c] == 0
            direction[r, c] = cancel(family[r, c]/a).subs(a, 0)
    assert cols(O+[direction]).rank() == 3
    assert change(direction, G, J) == -direction
    print("positive ranks 0 at 4, 5 at 2, orbit 2, invariant quotient 1")
    print("positive limit", direction.todok())


if __name__ == "__main__":
    frames()
    stabilizer()
    positive()
