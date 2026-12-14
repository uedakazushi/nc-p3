"""One-dimensional stabilizers of period-four windows. All arithmetic exact."""
from itertools import combinations, permutations, product
from math import gcd
from collections import Counter

from sympy import Matrix, diag, eye, symbols, cancel
from verify_quantum_attraction_fiber import WEIGHTS, ROTATION


def quantum():
    W = WEIGHTS
    perm = [p for p in permutations(range(4))
            if sum(p[i] > p[j] for i, j in combinations(range(4), 2)) % 2 == 0]

    def act(S, p):
        return tuple(sorted(W.index(tuple(W[i][j] for j in p)) for i in S))
    fixed = [j for j, w in enumerate(W)
             if (2*ROTATION[j]+w[2]-w[3]) % 4 == 0]
    assert fixed == [0, 1, 2, 11, 14, 17]
    assert all(({i for i in range(4) if W[j][i] == -1} in ({0, 1}, {2, 3}))
               == (j in fixed) for j in range(18))
    planes = set()
    for i, j in combinations(range(18), 2):
        n = Matrix(W[i][:3]).cross(Matrix(W[j][:3]))
        if n.is_zero_matrix:
            continue
        planes.add(tuple(h for h, w in enumerate(W) if n.dot(w[:3]) == 0))

    stats = Counter()
    exceptions = {}
    for plane in sorted(planes):
        assert len(plane) <= 4
        for n in range(3, len(plane)+1):
            for S in combinations(plane, n):
                if any(tuple(-v for v in W[i]) == W[j] for i, j in combinations(S, 2)):
                    continue
                assert n == 3
                mat = Matrix([W[i] for i in S])
                assert mat.rank() == 2
                a, b = mat.columnspace()
                rel = a.cross(b)
                rel = rel / gcd(*map(int, rel))
                if min(rel) >= 0 or max(rel) <= 0:
                    continue
                if sum(rel) < 0:
                    rel = -rel
                shift = sum(z*ROTATION[i] for z, i in zip(rel, S)) % 4
                stats[int(shift)] += 1
                if shift:
                    assert shift in (1, 3) and list(sorted(rel)) == [-1, 1, 1]
                    orbit = {act(S, p) for p in perm}
                    assert len(orbit) == 6
                    assert exceptions.setdefault(min(orbit), shift) == shift
                    if S == min(orbit):
                        assert list(rel) == [1, -1, 1]
                    assert sum(act(S, p) == S for p in perm) == 2
    print("planes", Counter(map(len, planes)), "positive triples", stats, exceptions)
    assert Counter(map(len, planes)) == {2: 36, 3: 4, 4: 21}
    assert stats == {0: 6, 1: 6, 3: 6}
    assert exceptions == {(0, 5, 11): 1, (0, 12, 17): 3}


def unequal():
    # Extremal evaluations require every indicated sum; weight seven is
    # impossible for an adjacent pair of profiles with larger gap two.
    for b in [(0, 1, 3, 4), (0, 1, 4, 5)]:
        a = range(4)
        required = (set(a[1:]) | set(b[1:]) | {3+j for j in b[:-1]}
                    | {b[-1]+i for i in a[:-1]})
        assert required == set(range(1, b[-1]+3))
    # Alternating profiles, coefficient of weight 2 in the Euler power sum.
    arrow = [(0, 1, 2, 3), (0, 1, 3, 4)]*2
    edge = tuple(range(1, 7))
    h = 7

    def two(*weights):
        return sum(sum(w) == 2 for w in product(*weights))
    val = two(*arrow) - sum(two(edge, arrow[i-2], arrow[i-1]) for i in range(4))
    val += sum(two(V, [h-w for w in V]) for V in arrow) + 2*two(edge, edge)
    assert val == -2


def check_pencils(double_root):
    a, p, q, r, t = symbols("a p q r t")
    C = Matrix([[p, q], [r, t]])
    J = Matrix([[0, 1], [1, 0]])
    U = lambda s: Matrix([[1, s], [0, 1]])
    if double_root:
        D = Matrix([[0, -1], [1, 1]])
        pairs = [D, D, J*D.inv().T, J*D.inv().T]
        G = [eye(2), U(1), eye(2), U(-1)]
        F = lambda v: Matrix([[v[0], v[1]], [v[1], 0]])
        target = -U(-1)*C*U(1).T
        ratio = -1
    else:
        D = Matrix([[1, 1], [1, a]])
        pairs = [D, D, D.inv().T, D.inv().T]
        G = [eye(2), diag(1, -1/a), eye(2), diag(1, -a)]
        F = lambda v: diag(*v)
        target = diag(-1, a)*C*diag(a, -1)
        ratio = -a
    A, B = [[F(d[:, i]) for d in pairs] for i in range(2)]
    C2 = B[0].T * B[3].inv() * C * A[1].inv().T * A[2]
    assert (C2 - target).applyfunc(cancel) == Matrix.zeros(2)
    assert (G[1]*C2*G[3].T-ratio*C).applyfunc(cancel) == Matrix.zeros(2)
    for i in (0, 1):
        for values in [A, B]:
            lhs = G[i+2]*values[i+2]*G[(i+3) % 4].T
            rhs = values[i]
            assert cancel(lhs.det()) != 0 and cancel(rhs.det()) != 0
            flat = list(zip(lhs, rhs))
            assert all(cancel(x*v-y*u) == 0
                       for (x, y), (u, v) in combinations(flat, 2))


if __name__ == "__main__":
    quantum()
    unequal()
    check_pencils(True)
    check_pencils(False)
    print("Euler and two half-turn identities OK")
