"""Exact fixed-conic restriction and Walsh anchor, over QQ(i), then F_97."""
from itertools import product

import sympy as s
from sympy.polys.matrices import DomainMatrix

I = s.I
J = s.Matrix([[0, 1], [-1, 0]])
PAULI = (s.Matrix([[0, 1], [1, 0]]), -I*J, s.diag(1, -1))
WORDS = tuple(product(range(4), repeat=4))


def plane_dimension(n):
    words = tuple(product(range(3), repeat=n))
    eqs = []
    for i in range(n if n == 4 else n-1):
        for rest in product(range(3), repeat=n-2):
            def index(a, b):
                q = (a, b) + rest
                return words.index(q[-i:] + q[:-i])
            for a, b in ((1, 0), (2, 0), (2, 1), (1, 1), (2, 2)):
                row = [0]*len(words)
                row[index(a, b)] = 1
                if a == b:
                    row[index(0, 0)] = -1
                else:
                    row[index(b, a)] = 1
                eqs.append(row)
    return 3**n - DomainMatrix.from_list(eqs, s.QQ).rank()


def completion(B, L, M, p):
    assert B.is_symmetric() and B.det() != 0
    D = B/B.det()
    lam = (L, M, L, M)
    v = J*B.inv()*p
    ps = (p, v, -p, -v)

    def entry(q):
        active = [i for i in range(4) if q[i] != 3]
        h = s.trace(s.prod(PAULI[x] if x < 3 else lam[i]*s.eye(2)
                           for i, x in enumerate(q)))/2
        if len(active) == 2:
            a, b = active
            if q[a] < 2 and q[b] < 2:
                if b-a == 2:
                    h += (B, D)[a][q[a], q[b]]
                else:
                    h += (1 if b-a == 1 else -1)*J[q[a], q[b]]
        if len(active) == 1:
            i = active[0]
            h += ps[i][q[i]] if q[i] < 2 else -I*lam[1-i % 2]
        if not active:
            h += -1-(p.T*B.inv()*p)[0]
        return s.expand(h)
    return {q: entry(q) for q in WORDS}


def cut(w, i):
    return s.Matrix(16, 16, lambda r, k: w[WORDS[16*r+k][-i:] + WORDS[16*r+k][:-i]])


def identities():
    a, b, c, L, M, x, y = s.symbols('a b c L M x y')
    B = s.Matrix([[a, b], [b, c]])
    p = s.Matrix([x, y])
    D = B/B.det()
    v = J*B.inv()*p
    w = completion(B, L, M, p)
    shifted = completion(D.applyfunc(s.cancel), M, L, v)
    assert all(s.cancel(w[q[-1:]+q[:-1]]-shifted[q]) == 0 for q in WORDS)
    # Full column reconstruction for the first edge. The shift identity
    # transports it to all edges. Coordinates 0..2 are in the plane.
    X = (*PAULI, L*s.eye(2))
    Y = (*PAULI, M*s.eye(2))
    F = [X[i]*Y[j] - int(i == j == 3)*I*PAULI[2]
         for i, j in product(range(4), repeat=2)]
    R = s.Matrix(16, 4, lambda i, j: F[i][j])
    # The two residual columns encode u0*s1-G*s0*u1-b0*s0*s1.
    G, G1 = B.inv()*J, D.inv()*J
    b0, b1 = B.inv()*p, D.inv()*v
    R = R.row_join(s.zeros(16, 2))
    R[3, 4] = R[7, 5] = 1
    R[12:14, 4:6] = -G.T
    R[15, 4:6] = -b0.T
    rows = [0, 1, 2, 6, 3, 7]
    A = cut(w, 0)
    inv = R[rows, :].inv()
    assert not inv.det().free_symbols
    assert all(s.cancel(f) == 0 for f in A-R*inv*A[rows, :])
    assert all(s.cancel(f) == 0 for f in G.T*J*G1-J)
    assert all(s.cancel(f) == 0 for f in G.T*J*b1-J*b0)


def bridge(b, p, r, h):
    alpha = p + r + b*p*r
    E = s.eye(16)
    f = [E[:, 12+j] + E[:, 4*j+3] for j in range(3)]
    Q = E[:, 0]+E[:, 5]+b*E[:, 10]+alpha*E[:, 15]
    k = [E[:, i]-E[:, j] for i, j in ((6, 9), (8, 2), (1, 4), (12, 3), (13, 7), (14, 11))]
    frame = s.Matrix.hstack(*f, Q, *k)
    expected = s.zeros(16)
    for rows, block in [
        ([0, 4, 8], [[p, 1, 0], [1, -b, h], [0, h, r-alpha]]),
        ([1, 5, 7], [[r, 1, 0], [1, -b, -h], [0, -h, p-alpha]]),
        ([2, 3, 6], [[b*alpha, h, 1], [h, 1, 0], [1, 0, -1]])
    ]:
        part = frame[:, rows]
        expected += part*s.Matrix(block)*part.T
    return expected


def quantum_limit():
    b, p, r, h = s.symbols("b p r h")
    M = bridge(b, p, r, h)
    for i, j, k, l in WORDS:
        err = M[4*i+j, 4*k+l] - M[4*j+k, 4*l+i]
        assert not s.rem(err, h**2-(1+b*p)*(1+b*r), h)
    M = bridge(0, 2, 3, 1)
    w = {q: M[4*q[0]+q[1], 4*q[2]+q[3]] for q in WORDS}
    derivative(w)
    T = s.Matrix([[0, 0, 0, 1], [1, -I, 0, 0], [1, I, 0, 0], [0, 0, 1, 0]])
    K = s.kronecker_product(T, T)
    M = K*M*K.T
    wt = [-1, -2, -2, -4]
    lead = {}
    for q in WORDS:
        a = M[4*q[0]+q[1], 4*q[2]+q[3]].expand()
        if not a:
            continue
        weight = sum(wt[j] for j in q)
        assert weight >= -9
        if weight == -9:
            assert len(set(q)) == 4
            lead[q] = a
    assert len(lead) == 24
    ratios = {(0, 1): -I, (0, 2): I, (0, 3): -1,
              (1, 2): I, (1, 3): 1, (2, 3): 1}
    for q, a in lead.items():
        for k in range(3):
            i, j = q[k:k+2]
            if i < j:
                swap = q[:k] + (j, i) + q[k+2:]
                assert not (lead[swap] + ratios[i, j]*a).expand()


def anchor(w):
    # Match the three rank-two blocks in the internal comparison family.
    h = s.Rational(1, 8)
    p, r = -s.Rational(5, 4), -s.Rational(17, 16)
    alpha = p + r + p*r
    assert (1+p)*(1+r) == h*h and alpha == h*h-1
    expected = bridge(1, p, r, h)
    T = s.diag(1, 1, 1, -I/2)
    T[3, 2] = h
    K = s.kronecker_product(T, T)
    assert K*cut(w, 0)*K.T == expected
    assert all(w[q[1:]+q[:1]] == v for q, v in w.items())


def derivative(w):
    field = s.GF(97)
    assert (22**2+1) % 97 == 0
    rows = []
    for i in range(2):
        M = cut(w, i)
        assert M.rank() == 6
        def integral(v):
            a, b = s.cancel(v.subs(I, 22)).as_numer_denom()
            return int(a)*pow(int(b), -1, 97) % 97
        assert DomainMatrix.from_list(M.applyfunc(integral).tolist(), field).rank() == 6
        for left, right in product(M.T.nullspace(), M.nullspace()):
            l, r = left.applyfunc(integral), right.applyfunc(integral)
            rows.append([l[4*q[i]+q[i+1]]*r[4*q[i+2]+q[(i+3) % 4]] for q in WORDS])
    assert DomainMatrix.from_list(rows, field).rank() == 180


if __name__ == '__main__':
    assert (plane_dimension(3), plane_dimension(4)) == (4, 1)
    w = completion(s.diag(2, s.Rational(1, 2)), 2, 2, s.zeros(2, 1))
    identities()
    quantum_limit()
    anchor(w)
    derivative(w)
    print('PASS: dimensions 4,1; symbolic edge, syzygy coefficients and shift; cyclic anchor and 256 entries over QQ(i); cyclic bridge, quantum limit, both ranks 180 mod 97.')
