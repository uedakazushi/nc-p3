"""All rank strata of quadrics through the quadratic Veronese threefold."""
from itertools import combinations, product

from sympy import Matrix, eye, I, zeros

triples = list(combinations(range(6), 3))


def partitions(n, m=6):
    if not n:
        yield ()
    for i in range(1, min(n, m)+1):
        for p in partitions(n-i, i):
            yield (i,)+p


def jordan_types():
    for size in partitions(6):
        for part in product(*(partitions(i) for i in size)):
            if all(sum(x) != sum(y) or x >= y for x, y in zip(part, part[1:])):
                yield part


def exterior(part):
    rev = []
    for p in part:
        for d in p:
            n = len(rev)
            rev.extend(range(n+d-1, n-1, -1))
    star, nil = zeros(20), zeros(20)
    for j, t in enumerate(triples):
        b = [rev[i] for i in range(6) if i not in t]
        parity = sum(t)-3+sum(i > k for i, k in combinations(b, 2))
        star[triples.index(tuple(sorted(b))), j] = (-1)**parity
        for i in t:
            if i and i-1 not in t and rev[i]+1 == rev[i-1]:
                new = tuple(k if k != i else k-1 for k in t)
                nil[triples.index(new), j] = 1
    assert nil*star == -star*nil
    assert star**2 in (eye(20), -eye(20))
    return (star if star**2 == eye(20) else I*star), nil


def strata():
    for part in jordan_types():
        sizes = list(map(sum, part))
        variables = len(sizes)
        z = sum(sum(j*d for j, d in enumerate(p)) for p in part)
        labels = [i for i, d in enumerate(sizes) for _ in range(d)]
        forms = Matrix([[sum(labels[j] == i for j in t) for i in range(variables)]
                        for t in triples])
        spaces = {tuple(Matrix([sizes]).rref()[0])}
        for f in forms[:10, :].tolist():  # triples containing index zero
            for w in list(spaces):
                m = Matrix(list(w)+f).reshape(len(w)//variables+1, variables)
                r, piv = m.rref()
                spaces.add(tuple(r[:len(piv), :]))
        star, nil = exterior(part)
        for w in sorted(spaces):
            basis = Matrix(w).reshape(len(w)//variables, variables).nullspace()
            if any(all(t[i] == t[j] for t in basis) for i, j in combinations(range(variables), 2)):
                continue
            ix = [j for j in range(20) if all((forms[j, :]*v)[0] == 0 for v in basis)]
            assert all(not star[j,k] for j in ix for k in set(range(20))-set(ix))
            for sign in [1, -1]:
                M = (star-sign*eye(20)).col_join(nil)[:, ix]
                yield len(ix)-M.rank(), 5+z-len(basis), part, ix, sign, M


def form(H, K):
    # Wedge pairing with the infinitesimal action on the exterior cube.
    W = zeros(20)
    D = zeros(20)
    for j, t in enumerate(triples):
        W[j, triples.index(tuple(i for i in range(6) if i not in t))] = (-1)**(sum(t)-3)
        for b in t:
            for i in range(6):
                y = tuple(i if k == b else k for k in t)
                if len(set(y)) == 3:
                    D[triples.index(tuple(sorted(y))), j] += H[i, b]*(-1)**sum(
                        a > c for a, c in combinations(y, 2))
    q = K.T*W*D*K
    assert q == q.T
    return q


def restrict(part, ix, M):
    K = eye(20)[:, ix]*Matrix.hstack(*M.nullspace())
    rev = []
    for p in part:
        for d in p:
            n = len(rev)
            rev.extend(range(n+d-1, n-1, -1))
    result = []
    for i in range(6):
        for j in range(i, 6):
            H = zeros(6)
            H[rev[i], j] = H[rev[j], i] = 1
            result.append(form(H, K))
    return result


def slice_check(L, n, seed):
    from random import Random
    for t in L:
        assert all(v.as_real_imag()[0].is_Integer and v.as_real_imag()[1].is_Integer for v in t)
    rng = Random(seed)
    s = L[0].rows
    q = [sum((t*rng.randint(-7, 7) for t in L), zeros(s)) for _ in range(n)]
    if n == 1:
        return q[0].rank() >= 3
    if n == 3 and q[0].rank() < 5:
        return False
    # A full row span on evaluation implies that the minors span all cubics.
    import itertools
    grid = [e for e in itertools.product(range(4), repeat=n) if sum(e) == 3]
    values = [sum((v*t for v, t in zip(z, q)), zeros(s)) for z in grid]
    rows = {}
    for a in combinations(range(s), 3):
        for b in combinations(range(s), 3):
            row = [int(H.extract(a,b).det().expand().subs(I,10)) % 101 for H in values]
            for i in sorted(rows):
                row = [(v-row[i]*u) % 101 for u,v in zip(rows[i], row)]
            if any(row):
                j = next(i for i,v in enumerate(row) if v)
                rows[j] = [u*pow(row[j],-1,101) % 101 for u in row]
            if len(rows) == len(grid):
                return True
    return False


def check_costs(data):
    costs = [0, 1, 3, 6, 6, 11, 11, 15, None, None, 20]
    assert len(data) == 246
    assert [min((t[1] for t in data if t[0] == k), default=None) for k in range(11)] == costs
    for s, c, p, ix, sg, M in data:
        if s not in (2, 3, 4, 5, 6) or c > {2:5, 3:6, 4:9, 5:12, 6:13}[s]:
            continue
        L = restrict(p, ix, M)
        r = Matrix([list(t) for t in L]).rank()
        if s == 2:
            assert c+r >= 6
        if s == 3:
            assert r >= 1
        if s == 4:
            assert r >= 6
            if c <= 7:
                assert any(slice_check(L, 8-c, j) for j in range(5)), (s,c,p)
        if s == 5:
            assert c+r >= 13
        if s == 6:
            assert any(slice_check(L, 3, j) for j in range(5)), (s,c,p)
    print("PASS: restrictions to the radical")


def double_roots():
    from sympy import diag, symbols, Poly
    star, _ = exterior(((2,), (2,), (2,)))
    K = Matrix.hstack(*(star-eye(20)).nullspace())
    J = diag(*([Matrix([[0,1],[1,0]])]*3))
    def block(a,b):
        return Matrix([[a+b,a-b],[a-b,a+b]])/2
    S = diag(eye(2), block(2,-3), block(4,-5))
    N = diag(*(Matrix([[v,1],[0,v]]) for v in (1,2,-3)))
    if form(N,K).rank() != 8:
        N = diag(J[:2,:2],eye(4))*N*diag(J[:2,:2],eye(4))
    assert form(N,K).rank() == form(S,K).rank() == 8
    R = eye(6)
    for v in [[1,3,-2,1,4,1], [1,2,4,3,1,2], [3,-1,1,0,3,2], [2,1,3,-1,2,0]]:
        x = Matrix(v)
        R = (eye(6)-2*x*x.T*J/(x.T*J*x)[0])*R
    assert R.det() == 1 and R.T*J*R == J
    t = symbols('t')
    for A, B in [(S,S),(S,N),(N,N)]:
        P = form(A,K)
        Q = form(R*B*R.inv(), K)
        f = Poly((P+t*Q).det(method='domain-ge'),t)
        print(f.degree(),f.sqf_part().degree())
        assert f.degree() == 8 and f.sqf_part().degree() == 7


def simple_roots():
    from flint import nmod_mat as Mat
    from itertools import combinations_with_replacement
    p = 101
    pairs = list(combinations_with_replacement(range(4), 2))

    def ix(i, j):
        return pairs.index(tuple(sorted((i, j))))

    L = []
    for i, j in combinations(range(4), 2):
        for k, l in combinations(range(4), 2):
            u = Mat(10, 10, p)
            u[ix(i,k),ix(j,l)] = 1
            u[ix(i,l),ix(j,k)] = -1
            t = u+u.transpose()
            if Mat([list(a.entries()) for a in L+[t]], p).rank() > len(L):
                L.append(t)
    assert len(L) == 20
    a = [43,51,18,67,27,79,47,100,14,94,91,7,65,48,31,7,25,10,53,18]
    b = [55,82,27,28,19,6,46,80,59,90,7,59,77,99,63,88,54,61,77,78]
    q, r = [sum((h*t for h,t in zip(L,z)), Mat(10,10,p)) for z in [a,b]]
    H = q.inv()*r
    # F_101[sqrt(2)] via its regular representation
    assert pow(2,50,p) == p-1
    def lift(U, V):
        rows = lambda M: M.tolist()
        return Mat([a+b for a,b in zip(rows(U),rows(2*V))]+
                   [a+b for a,b in zip(rows(V),rows(U))], p)
    E = Mat(10,10,[int(i==j) for i in range(10) for j in range(10)],p)
    roots = [(99,0),(57,0)]
    for g, h in [(2,100),(20,7),(72,55),(77,98)]:
        roots.extend((u,v) for u,v in product(range(p),repeat=2)
                     if (u*u+2*v*v+g*u+h)%p == (2*u*v+g*v)%p == 0)
    assert len(set(roots)) == len(roots) == 10
    vec = []
    for u,v in roots:
        K,n = lift(H-u*E,-v*E).nullspace()
        assert n == 2
        vec.append(Mat(20,1,[K[i,0] for i in range(20)],p))
    assert Mat([list(t.entries()) for t in vec],p).rank() == 10
    cross = {}
    for i,j in combinations(range(10),2):
        x, y = vec[i], vec[j]
        U, V = [], []
        for t in L:
            z = lift(t,Mat(10,10,p))*x
            U.append(sum(y[k,0]*z[k,0]+2*y[k+10,0]*z[k+10,0] for k in range(10)))
            V.append(sum(y[k,0]*z[k+10,0]+y[k+10,0]*z[k,0] for k in range(10)))
        cross[i,j] = U,V
    for m in (4,5):
        ranks = set()
        for selected in combinations(range(10),m):
            rows = [cross[i,j] for i,j in cross if (i in selected) != (j in selected)]
            ranks.add(lift(Mat([u for u,v in rows],p), Mat([v for u,v in rows],p)).rank())
        print(m,ranks)
        assert ranks == {36}


if __name__ == '__main__':
    data = list(strata())
    print(len(data), 'signed strata before identifying permutations')
    for k in sorted(set(t[0] for t in data)):
        cost = min(t[1] for t in data if t[0] == k)
        types = {t[2] for t in data if t[:2] == (k, cost)}
        print(k, cost, sorted(types))
    check_costs(data)
    double_roots()
    simple_roots()
