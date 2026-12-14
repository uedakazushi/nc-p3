"""Regression tests for the finite-edge recognition algorithm."""
from itertools import combinations, combinations_with_replacement, permutations

from finite_rank_recognition import I, Paths, ONE, directions, monomials, product, recognize, sp
from verify_klein_two_doublets import gram, other_completion, cross_blocks


def binary_sample(both):
    moments = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31]
    g = sp.Matrix(6, 6, lambda i, j: moments[i+j])
    y = [3, 1, 4, 1, 5, 9, 2, 6, 5]
    if both:
        y = [2, 3]
        for j in range(7):
            y.append(y[-1]+moments[j+4]+2*moments[j+1])
    extra = g.inv()*sp.Matrix(6, 4, lambda i, j: y[i+j])
    r = sp.Matrix.hstack(*[sp.eye(6)[:, i:i+4] for i in range(3)], extra).T
    return r*g*r.T


def symmetric_sample():
    # Inverse system of a four-quadric complete intersection.
    quads = [[1,3,-2,0,0,0,1,1,0,1], [0,1,3,1,1,0,3,0,1,3],
             [3,2,0,1,2,1,5,0,0,1], [0,1,2,0,2,1,5,7,0,0]]
    pos = {w: i for i, w in enumerate(monomials(4))}
    matrix = sp.zeros(40, 35)
    for k, q in enumerate(quads):
        for j, u in enumerate(monomials(2)):
            for v, c in zip(monomials(2), q):
                matrix[10*k+j, pos[tuple(sorted(u+v))]] = c
    f, = matrix.nullspace()
    return sp.Matrix(16, 16, [f[pos[tuple(sorted(w))]] for w in product(I, repeat=4)])


def change(w):
    m = [sp.eye(4) for _ in I]
    for i in I:
        m[i][i, (i+1) % 4] = i+1
    return sp.kronecker_product(*m[:2])*w*sp.kronecker_product(*m[2:]).T


def walsh_sample():
    u, v = sp.Matrix([[1,2],[3,5]]), sp.Matrix([[2,3],[5,7]])
    a = sp.Matrix([[2,1],[5,3]])
    return gram(u, v, a, other_completion(a, *cross_blocks(u, v)))


def nodal(c):
    x=sp.Symbol("x")
    def sections(t):
        return [1+t*x**4,x,x**2,x**3]
    m=sp.Matrix([[sp.expand(u*v).coeff(x,j) for j in range(8)]
                 for u,v in product(sections(2),sections(c))])
    pencil=sp.Matrix([[2,3,4,5,3,2,1,2],[5,7,1,2,4,5,2,3]])
    r=m*sp.Matrix.hstack(*pencil.nullspace())
    pairs=list(combinations_with_replacement(range(6),2))
    rows=[]
    for i,k in combinations(I,2):
        for j,l in combinations(I,2):
            b=r[4*i+j,:].T*r[4*k+l,:]-r[4*i+l,:].T*r[4*k+j,:]
            rows.append([b[u,v]+(0 if u==v else b[v,u]) for u,v in pairs])
    params,=sp.Matrix(rows).nullspace()
    g=sp.zeros(6)
    for (u,v),a in zip(pairs,params):
        g[u,v]=g[v,u]=a
    return r*g*r.T

def normal_cut():
    # Quantum polynomial ring. The four normal fourth powers are not central.
    edges = [[{4*j+i: ONE, 4*i+j: -2*ONE} for i, j in combinations(I, 2)] for p in I]
    quartics = [[{(i,)*4: ONE} for i in I] for p in I]
    cut = Paths(edges, quartics)
    for n in range(1, 13):
        assert cut.check(n, sum(sum(w) == n for w in product(I, repeat=4)))
    assert cut.top_socle(12)
    assert cut.check(13, 0)
    # A bad direction on the same AS algebra leaves a free variable.
    bad = Paths(edges, [q[:-1]+[q[0]] for q in quartics])
    for n in range(1, 14):
        assert bad.check(n, sum(sum(w) <= n for w in product(I, repeat=3)))
    assert not bad.check(14, 0)


def main():
    normal_cut()
    # Synthetic right multiplication with a kernel in degree one.
    dummy = Paths(None)
    for p in I:
        dummy.bases[p] += [[(i,) for i in I], [(0, 0)]]
        dummy.steps[p] += [{j: {j: ONE} for j in I},
                           {4*i+j: ({0: ONE} if i == j else {}) for i, j in product(I, repeat=2)}]
    assert dummy.top_socle(2)
    dummy.steps[3][2][15] = {}
    assert not dummy.top_socle(2)
    points = list(directions())
    assert len(set(points)) == 35 and all(p[3] == 0 for p in points)
    assert sp.Matrix([[sp.prod(x**j for x, j in zip(p[:3], b)) for b in
                       product(range(5), repeat=3) if sum(b) <= 4]
                      for p in points]).to_DM().rank() == 35
    full = [a for a in product(range(5), repeat=4) if sum(a) <= 4]
    assert set(points) <= set(full)
    assert sp.Matrix([[sp.prod(x**j for x, j in zip(p, b)) for b in
                       product(range(5), repeat=4) if sum(b) <= 4]
                      for p in full]).to_DM().rank() == 70
    poly = sp.zeros(16)
    for i, j, k, l in permutations(I):
        poly[4*i+j, 4*k+l] = sp.LeviCivita(i, j, k, l)
    for name, w, expected in [
        ("zero", sp.zeros(16), "outside-X"),
        ("polynomial", poly, "positive-dimensional"),
        ("binary", change(binary_sample(False)), []),
        ("binary-reversed", binary_sample(False)[[4*j+i for i, j in product(I, repeat=2)],
                                                 [4*j+i for i, j in product(I, repeat=2)]], []),
        ("two orientations", binary_sample(True), []),
        ("symmetric CI", change(symmetric_sample()), ["B"]),
        ("nodal two-torsion", nodal(-2), ["B", "W"]),
        ("nodal general difference", nodal(3), ["B"]),
        ("Walsh", walsh_sample(), ["W"]),
    ]:
        actual = recognize(w, compare_lifts=True)
        print(name, actual, flush=True)
        assert actual == expected


if __name__ == "__main__":
    main()
