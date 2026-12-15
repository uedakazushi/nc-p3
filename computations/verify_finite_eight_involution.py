"""Check eight-support formulas. QQ[t,h] identities and rational local jet tests."""
from itertools import combinations, product, permutations
import sympy as s


def identities():
    a, b, c, t, h, m, z, x, y, u, v, A, B, C = s.symbols("a b c t h m z x y u v A B C")
    # The trace equation multiplied by the free nonzero off-diagonal.
    r = (A-a)/t
    lhs = a*(a*B/C+a*C/B+B*C/a-h+r*(1+t**2))
    rhs = (B/C+C/B-t-1/t)*a**2 + ((1+t**2)*A/t-h)*a+B*C
    assert (lhs-rhs).cancel() == 0
    assert ((B/C+C/B-t-1/t) - (B-t*C)*(t*B-C)/(t*B*C)).cancel() == 0
    assert s.expand((u+v)*(x+y) - (v-u)*(x-y) - 2*(u*x+v*y)) == 0
    # Compare the first nonzero coefficient at the cross pair in row III.
    d, e = s.symbols("d e")
    sol = s.solve([t*d+e, d+t*e-4], (d, e))
    assert ((t*d-e).subs(sol)-8*t/(1-t**2)).cancel() == 0
    # Residues at the three distinct poles.
    for i in (0, 1):
        assert sum(q**i/((q-j)*(q-k)) for q, j, k in
                   ((a,b,c), (b,c,a), (c,a,b))).cancel() == 0
    print("PASS rational identities")


def data(row, t, h):
    return {
        1: ([1, 0, 0], [1, t, 0], h),
        2: ([1, 0, 0], [0, 1, t], h),
        3: ([1, t, 0], [h*t, 1, t], h*(1+t**2)),
        4: ([1, t, 0], [h*t, t, 1], h*(1+t**2)),
    }[row]


def equations(p, coeff, T):
    mats = [s.diag(1, -1, 0, 0), s.diag(1, 0, -1, 0)]
    M = s.zeros(4)
    M[0, 0], M[3, 3] = T, 1
    for (i, j), c in zip(combinations(range(3), 2), coeff):
        M[i, j] = M[j, i] = c
    N = s.zeros(4)
    for i, a in enumerate(p):
        N[i, 3] = N[3, i] = a
    return s.Matrix.hstack(*(m.reshape(16, 1) for m in mats+[M, N]))


def stabilizer(row, t, h):
    L = equations(*data(row, t, h))
    H = []
    for perm in permutations(range(3)):
        for a, b in product([1, -1], repeat=2):
            S = s.eye(4)[:, list(perm)+[3]]*s.diag(1, a, b, 1)
            # All admissible last multipliers in these tests are eighth roots.
            for j in range(4):
                # Apply the square to the even block. The odd column is a line.
                W = s.Matrix(s.kronecker_product(S, S)*L)
                W[15, 2] *= s.I**j
                if L.row_join(W).rank() == 4:
                    H.append((S, j))
    order = len(H)*2
    if order == 8:
        assert any(j % 2 and S**4 == s.eye(4) for S, j in H)
    elif order == 4:
        assert any(j == 2 for S, j in H) == (h == 0)
    return order


def local_lengths(row, t, h, expected):
    p, q, T = data(row, t, h)
    p = s.Matrix(p)
    X = s.Matrix(s.symbols("x0:3"))
    Y = s.Matrix(s.symbols("y0:3"))
    z, m = s.symbols("z m")
    L = equations(p, q, T)
    skew = []
    for i, j in combinations(range(4), 2):
        K = s.zeros(4)
        K[i, j], K[j, i] = 1, -1
        skew.append(K.reshape(16, 1))
    L = s.Matrix.hstack(L, *skew)
    F = s.Matrix.vstack(*(v.T for v in L.T.nullspace()))*s.kronecker_product(
        X.col_join(s.Matrix([z])), Y.col_join(s.Matrix([m])))
    points = [([0, 0, 0, 1], list(p)+[0])]
    for i, j in combinations(range(3), 2):
        a, b = s.eye(3)[:, i], s.eye(3)[:, j]
        points.append((list(a+b)+[0], list(a-b)+[0]))
    variables = list(X)+[z]+list(Y)+[m]
    lengths = []
    for P, Q in points:
        point = s.Matrix(P+Q)
        assert F.subs(dict(zip(variables, point))) == s.zeros(6, 1)
        skip = {next(i for i in inds if point[i]) for inds in (range(4), range(4,8))}
        free = [i for i in range(8) if i not in skip]
        J = F.jacobian(variables).subs(dict(zip(variables, point)))[:, free]
        if J.rank() == 6:
            lengths.append(1)
            continue
        assert J.rank() == 5
        # Continue a generator of the tangent line. At each level solve
        # the same Jacobian system with zero parameter correction.
        v = J.nullspace()[0]
        pivot = next(i for i in range(6) if v[i])
        v /= v[pivot]
        G = J.col_join(s.eye(6)[pivot, :])
        rows = list(G.T.rref()[1])
        inverse = G[rows, :].inv()

        def lift(v):
            return s.Matrix([v[free.index(i)] if i in free else 0 for i in range(8)])

        jets = [point, lift(v)]
        relations = s.Matrix.vstack(*(w.T for w in L.T.nullspace()))
        for n in range(2, 21):
            obstruction = sum((s.kronecker_product(jets[i][:4, :], jets[n-i][4:, :])
                               for i in range(1, n)), s.zeros(16, 1))
            target = (-relations*obstruction).col_join(s.zeros(1, 1))
            v = inverse*target[rows, :]
            if G*v != target:
                lengths.append(n)
                break
            jets.append(lift(v))
    assert lengths == expected and 2*sum(lengths) == 20, (row, lengths)
    print("PASS local lengths", row, t, h, lengths)


def rank_eight():
    # Literal four-slot coefficients over Q(g), including the odd block.
    g = s.symbols("g")
    J = s.Matrix([[1, 2], [0, 1]])
    B = s.Matrix([[0, 1], [1, 0]])
    K = -J.inv().T*B
    S = s.eye(4)[:, [1, 0, 3, 2]]
    C = (s.eye(4)-g*S)/(1-g*g)
    R = s.zeros(16, 6)
    for i in range(3):
        R[4*i+i, 0] = 1
        j, k = (i+1)%3, (i+2)%3
        R[4*j+k, i+1] = R[4*k+j, i+1] = 1
    R[15, 2], R[15, 3] = g, 1
    for i in range(2):
        R[12+i, 4+i] = -1
        for j in range(2):
            R[4*i+3, 4+j] = J[j, i]
    W = (R*s.diag(C, K)*R.T).applyfunc(s.cancel)
    other = s.zeros(16)
    for i, j, k, l in product(range(4), repeat=4):
        w = W[4*i+j, 4*k+l]
        assert w == W[4*k+j, 4*i+l] == W[4*i+l, 4*k+j]
        other[4*i+k, 4*j+l] = w
    for M, rank in [(W, 6), (other, 8)]:
        rows = list(M.T.rref()[1])
        cols = list(M.rref()[1])
        assert len(rows) == len(cols) == rank
        det = M[rows, cols].det(method="domain-ge").cancel()
        num, den = det.as_numer_denom()
        for term in (num, den):
            assert all(f in [g-1, g+1] for f, _ in s.factor_list(term)[1])
    F = s.diag(1, -1, -1, s.I)
    transformed = s.kronecker_product(F, F)*R
    transpose = R[[4*j+i for i in range(4) for j in range(4)], :]
    assert transformed.row_join(transpose).rank() == 6
    print("PASS rank eight: opposite symmetries, ranks on g^2 != 1 and swap")


if __name__ == "__main__":
    identities()
    for i, lengths in enumerate(([3,3,3,1], [1,3,5,1], [5,3,1,1], [1,7,1,1]), 1):
        local_lengths(i, 2, 1, lengths)
        local_lengths(i, 2, 0, lengths)
        assert stabilizer(i, 2, 1) == 2 and stabilizer(i, 2, 0) == 4
        assert stabilizer(i, s.I, 0) == (4 if i == 2 else 8)
    assert stabilizer(1, 1, 1) == 4
    print("PASS exceptional stabilizers")
    rank_eight()
