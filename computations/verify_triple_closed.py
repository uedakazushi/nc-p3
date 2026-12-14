"""Closed negative/reflection intersection. Exact arithmetic over Q(i)."""
from itertools import combinations, combinations_with_replacement, product, permutations
from sympy import (I, Matrix, Poly, ZZ, cancel, expand, prod, symbols, zeros)
from sympy.polys.matrices import DomainMatrix
from sympy.polys.matrices.normalforms import smith_normal_decomp
from verify_negative_reflection_incidence import WORDS, PAIRS, D, blocks, twist, q, witness

a, b, delta, blocks4 = blocks()
X = symbols("X")


def aligned(x, y, z, u):
    if x ^ y ^ z ^ u != 1:
        return 0
    return twist((x, y, z ^ 1, u ^ 1))*q[z ^ 1]*q[u]*blocks4[x ^ y][x, z ^ 1]


def closed():
    # Normalize the modulus of delta to 2. Each of these three groups of
    # words has constant absolute value, and uniform slot marginals.
    groups = [[], [], []]
    for w in WORDS:
        c = aligned(*w)
        j = sum(v >> 1 for v in w)
        assert j in [0, 2, 4]
        v = cancel(c*(delta/2)**(j//2-1)) if j == 4 else c
        for i, r in enumerate([1, a, b]):
            if cancel(v/r) in (1, -1, I, -I):
                groups[i].append(w)
                break
        else:
            raise AssertionError(w)
    for g in groups:
        assert len({sum(w[j] == i for w in g) for i in D for j in D}) == 1
    print("balanced groups", list(map(len, groups)))


def relation_basis():
    basis = []
    for c, M in enumerate(blocks4):
        for col in range(2 if c < 2 else 1):
            basis.append(Matrix(4, 4, lambda i, j: M[i, col] if i ^ j == c else 0))
    return basis


def equations():
    R = relation_basis()
    t = symbols("t:6")
    L = sum((v*A for v, A in zip(t, R)), zeros(4))
    yield t, [L.extract(i, j).det().expand() for i, j in product(PAIRS, repeat=2)]
    x = symbols("x:4")
    for side in (R, [A.T for A in R]):
        M = Matrix.hstack(*(A*Matrix(x) for A in side))
        yield x, [expand(M.extract(i, j).det())
                  for i in combinations(D, 3) for j in combinations(range(6), 3)]


def regularity():
    for p in D:
        O = Matrix(4, 4, lambda i, j: blocks4[i ^ j][i, i ^ p])
        assert O.rank() == 2
        # The rank is two at every admitted point (including endpoints).
        minors = [cancel(O.extract(i, j).det().subs({a: (X+1)/2, b: (X-1)/2}))
                  for i, j in product(PAIRS, repeat=2)]
        common = Poly(0, X, extension=I)
        for v in minors:
            common = common.gcd(Poly(cancel(v*X**2), X, extension=I))
        assert common.length() == 1
    for n, (t, eq) in enumerate(equations()):
        pols = [Poly(expand(cancel(e.subs({a: (X+1)/2, b: (X-1)/2})*X**3)), *t)
                for e in eq]
        pols = [p for p in pols if not p.is_zero]
        if not n:
            pols = [p*u for p in pols for u in t]
        L = list(combinations_with_replacement(range(len(t)), 3))
        mat = Matrix([[p.coeff_monomial(tuple(c.count(i) for i in range(len(t))))
                       for c in L] for p in pols])
        colors = [0, 0, 1, 1, 2, 3] if not n else D
        for j in D:
            c = [k for k, (s, u, v) in enumerate(L) if colors[s]^colors[u]^colors[v] == j]
            N = mat[:, c]
            rows = N.subs(X, 3).T.rref()[1]
            assert len(rows) == len(c)
            assert mat[list(rows), [i for i in range(len(L)) if i not in c]].is_zero_matrix
            v = Poly(N[list(rows), :].det(method='domain-ge'), X, extension=I)
            assert not v.is_zero
            mult = []
            for root in (0, 1, -1, I, -I):
                h = 0
                while v.eval(root) == 0:
                    v = v.exquo(Poly(X-root, X, extension=I))
                    h += 1
                mult.append(h)
            assert v.degree() == 0
            print("block", n, j, len(c), mult, flush=True)
    for A, B in [(1, 0), (0, 1)]:
        witness(a, b, [M.subs({a: A, b: B}) for M in blocks4])
    x = Matrix([symbols('s'), 0, 1, 0])
    M = Matrix.hstack(*(A.subs({a: I, b: 1})*x for A in relation_basis()))
    for i in combinations(D, 3):
        for j in combinations(range(6), 3):
            assert Poly(M.extract(i, j).det(), x[0], extension=I).rem(
                Poly(x[0]**2+I, x[0], extension=I)).is_zero


def comparisons():
    for c in (0, 1):
        M = Matrix(4, 4, lambda x, y: aligned(x, y, x ^ c, y ^ c ^ 1))
        if c:
            M = M.T
        assert M.rank() == 2
        minors = [cancel(M[[i, j], [0, 2]].det()) for i, j in PAIRS]
        assert all(not cancel(v.subs({a: 2, b: 1})) == 0 for v in minors)
        assert cancel(prod(minors)*delta**5/(a*b*(a*a+b*b)**4)) in (8*I, -8*I)
    ratios = set()
    for x, y, z in product(D, repeat=3):
        if x ^ z in (2, 3):
            u = x ^ y ^ z ^ 1
            ratios.add(cancel(aligned(x, y, x, y ^ 1)*aligned(z, u, z, u ^ 1)
                              / (aligned(x, y, z, u)*aligned(x, y ^ 1, z, u ^ 1))))
    assert ratios == {1, cancel(2*I*a*b/delta), cancel(-2*I*a*b/delta)}
    C = Matrix([[int(x == i)+int(z == i) for i in D]
                + [int(y == i)+int(u == i) for i in D] for x, y, z, u in WORDS])
    M, L, R = [x.to_Matrix() for x in smith_normal_decomp(
        DomainMatrix.from_Matrix(C).convert_to(ZZ))]
    assert M == L*C*R and abs(L.det()) == abs(R.det()) == 1
    assert list(M.diagonal()) == [1, 1, 1, 1, 1, 2, 4, 0]
    for A, B, p in [(b, a, [0, 1, 3, 2]), (-a, b, [2, 3, 1, 0])]:
        v = [cancel(aligned(p[y], p[x], p[u], p[z]).xreplace({a: A, b: B})
                    / aligned(x, y, z, u)) for x, y, z, u in WORDS]
        assert all(cancel(prod(r**k for r, k in zip(v, row) if k)) == 1
                   for row in L[7:, :].tolist())
    # The three labels 1, r, -r are distinct on the smooth locus.
    def label(x, y, z):
        u = x ^ y ^ z ^ 1
        return cancel(aligned(x, y, x, y ^ 1)*aligned(z, u, z, u ^ 1)
                      / (aligned(x, y, z, u)*aligned(x, y ^ 1, z, u ^ 1)))
    labels = {(x, y, z): label(x, y, z) for x, y, z in product(D, repeat=3) if x ^ z > 1}
    perms = [p for p in permutations(D) if p[0] ^ p[1] == 1]
    possible = []
    for p, r in product(perms, repeat=2):
        if any(p[x] ^ r[y] ^ p[z] ^ r[u] != 1 for x, y, z, u in WORDS):
            continue
        if any(labels[p[x], r[y], p[z]] != lab for (x, y, z), lab in labels.items()):
            continue
        possible.append((p, r))
        v = [cancel(aligned(p[x], r[y], p[z], r[u])/aligned(x, y, z, u))
             for x, y, z, u in WORDS]
        defects = {cancel(prod(f**k for f, k in zip(v, row) if k))
                   for row in L[7:, :].tolist()}
        assert defects == ({1} if p[0] < 2 else {1, a**4/b**4, -a**2/b**2})
    assert set(possible) == {(tuple(x ^ i for x in D), tuple(y ^ j for y in D))
                             for i in D for j in [i, i ^ 1]}
    print("opposite minors, balanced ratios and two changes of parameter OK")


if __name__ == "__main__":
    closed()
    comparisons()
    regularity()
