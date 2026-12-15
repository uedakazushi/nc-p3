"""Exact normal representation at the torus end of BCW, over Q(i,sqrt(2))."""
from itertools import combinations_with_replacement, product
from sympy import I, Matrix, diag, eye, kronecker_product as kron, sqrt, zeros
from verify_negative_reflection_incidence import PAIRS, WORDS, blocks, q, twist


def endpoint():
    a, b, _, matrices = blocks()
    base = zeros(16)
    for x, y, z, u in WORDS:
        value = matrices[x ^ y][x, z ^ 1].subs({a: 0, b: 1})
        base[4*x+y, 4*z+u] = twist((x, y, z ^ 1, u ^ 1))*q[z ^ 1]*q[u]*value
    e = Matrix([[1,I,0,0], [0,0,1,-1], [0,0,1,1], [1,-I,0,0]])
    f = Matrix([[0,0,1,1], [1,I,0,0], [1,-I,0,0], [0,0,1,-1]])
    w = kron(e, f)*base*kron(e, f).T
    h = I/sqrt(2)
    p = eye(4)[:, [2,3,0,1]]
    u = f*p*diag(1,I,h,I*h)*e.inv()
    v = e*p*diag(I,1,I*h,h)*f.inv()
    assert u*v == -eye(4)/sqrt(2)
    assert u == diag(1,h,h,1) and v == diag(-1/sqrt(2),I,I,-1/sqrt(2))
    return w.applyfunc(lambda x: x.expand()), u, v


def pair(i, j, symmetric=False):
    m = zeros(4)
    m[i,j] = 1
    m[j,i] = 1 if symmetric else -1
    return m


def wedge(m):
    return Matrix(6, 6, lambda i, j: m.extract(PAIRS[i], PAIRS[j]).det())


def verify():
    w, u, v = endpoint()
    assert w == w.T and w.rank() == 6
    n = Matrix.hstack(*w.nullspace())
    # Flatten by opposite pairs, then extract the two symmetric equations.
    opp = Matrix(16,16, lambda x,y: w[4*(x//4)+y//4,4*(x%4)+y%4])
    assert opp.rank() == 8
    z = Matrix.hstack(*(c+c.reshape(4,4).T.reshape(16,1) for c in opp.T.nullspace()))
    z = Matrix.hstack(*z.columnspace())
    assert z.cols == 2
    cols = [(n.T*kron(pair(*a),pair(*b))*n).reshape(100,1)
            for a,b in product(PAIRS, repeat=2)]
    space = Matrix.hstack(*cols).nullspace()
    assert len(space) == 1
    d = space[0].reshape(6,6)
    g = (diag(I,1,-1,-I), diag(1,I,-I,-1))
    l = (diag(-1, Matrix([[0,-I],[I,0]]), 1), diag(1, Matrix([[0,1],[1,0]]), 1))
    r = eye(4)[:, ::-1]
    weights = [1,0,0,-1]
    for j,k in product(range(16), repeat=2):
        degree = sum(weights[x] for x in (j//4,j%4,k//4,k%4))
        if degree:
            assert not w[j,k]
    for j,k in product(range(6), repeat=2):
        if sum(weights[x] for x in PAIRS[j]+PAIRS[k]):
            assert not d[j,k]
    for m, sign in [(g[0],1),(l[0],-1),(r,1)]:
        det = z.gauss_jordan_solve(kron(m.T,m.T)*z)[0].det()
        assert det == sign*m.det()
    swap = eye(16)[:, [j+4*k for j,k in product(range(4), repeat=2)]]
    for a,b,c in product(range(2), repeat=3):
        m = r**a*l[0]**b*g[0]**c*v
        n1 = r**a*l[1]**b*g[1]**c*u
        chi = (-1)**(a+c)*I**2/2
        f = kron(m,n1)*swap
        assert (f*w*f.T-chi*w).applyfunc(lambda x: x.expand()).is_zero_matrix
        assert -wedge(m)*d.T*wedge(n1).T == (-1)**(1+b)*chi*d
        if b == 0:
            assert (m*n1).is_diagonal() and len(set((m*n1).diagonal())) == 1
    sym = list(combinations_with_replacement(range(4), 2))
    for switch in (False, True):
        dims = []
        for degree in range(-3,4):
            cols = []
            for a,b in product(PAIRS, sym):
                if sum(weights[j] for j in a+b) != degree:
                    continue
                m1, m2 = pair(*a), pair(*b, symmetric=True)
                tensor = kron(m2,m1) if switch else kron(m1,m2)
                cols.append((n.T*tensor*n).reshape(100,1))
            dims.append(len(cols)-Matrix.hstack(*cols).rank())
        assert dims == [0,1,4,6,4,1,0]
    print("BCW: Picard signs, eight normalized double-negative actions and both mixed weight tables.")


if __name__ == "__main__":
    verify()
