"""Exact one-edge and full-window rank tests, including nonreduced curves."""
from itertools import combinations, product
from random import Random

from finite_rank_recognition import (I, edge_cokernel, finite_edge, graph_profile,
                                     maximal_minors, minor_cokernel,
                                     rank_three_everywhere, recognize, sparse, sp)
from verify_finite_rank_recognition import binary_sample, change, symmetric_sample
from verify_positive_rank_recognition import singular_extension, skew


def degree_data(d, g):
    return dict(dimension=1, degree=d, arithmetic_genus=g, finite_defect=18-4*d+2*g)


def graph_edges(d):
    # Random-looking but fixed six equations through d successive diagonal
    # coordinate lines. Only the edge computation is tested, not completion.
    rng = Random(57)
    equations = []
    for a in range(6):
        row = sp.Matrix(4, 4, [rng.randrange(-4, 5) for _ in range(16)])
        for i in range(d):
            j = (i+1) % 4
            row[i, i] = row[j, j] = 0
            row[i, j] = -row[j, i]
        equations.append(sparse(row))
    return equations


def quintic():
    # Projection of two different complete nodal quintic systems.
    x = sp.Symbol("x")
    a = [1+2*x**5, x, x**2, x**3, x**4]
    b = [1+3*x**5, x, x**2, x**3, x**4]
    u = [v+c*a[-1] for v, c in zip(a, [2, 5, 1, -1])]
    v = [w+c*b[0] for w, c in zip(b[1:], [4, 0, 2, 3])]
    m = sp.Matrix([[sp.expand(p*q).coeff(x, j) for p, q in product(u, v)]
                   for j in range(10)])
    return [sparse(r) for r in m.nullspace()]


def septic():
    rows = []
    for i, j in combinations(range(3), 2):
        row = sp.zeros(4)
        row[i, j], row[j, i] = 1, -1
        rows.append(sparse(row))
    for i, sign in enumerate([-1, 1, -1]):
        row = sp.zeros(4)
        if i == 2:
            row[3, 3], row[2, 2] = 1, -1
        else:
            row[3, i], row[i, 3] = 1, sign
        rows.append(sparse(row))
    return rows


def check_edge(edge, expected):
    assert len(edge) == 6
    assert all(rank_three_everywhere(edge, side) for side in [True, False])
    actual = graph_profile(edge)
    print(actual, flush=True)
    assert actual == expected
    assert finite_edge(edge) == (actual["dimension"] == 0)
    assert (edge_cokernel(edge, 4) == 20) == (actual["dimension"] == 0)
    minors = maximal_minors(edge)
    if actual["dimension"] == 0:
        assert all(minor_cokernel(minors, n) == 20 for n in range(4, 9))
    else:
        assert minor_cokernel(minors, 6) > 20
    if actual["dimension"] == 1:
        d = actual["degree"]
        g = actual["arithmetic_genus"]
        assert minor_cokernel(minors, 8) == 19+4*d+g
        assert [edge_cokernel(edge, l) for l in (5, 6)] == [19+3*d+g, 19+4*d+g]
        nullities = [edge_cokernel(edge, l)-offset for l, offset in [(1, 16), (2, 20)]]
        assert nullities == ([1, 4] if d == 7 else [0, 2] if d == 6
                             else [0, nullities[1]])
        if d < 6:
            assert 0 <= nullities[1] <= 1


def pencil_identity(rel):
    # Six coordinate lines. Their four trivalent vertices are non-Gorenstein.
    from finite_rank_recognition import monomials
    x = sp.symbols('x:4')
    a = sp.Matrix(4, 6, lambda j, i: sum(sp.Rational(str(rel[i].get(4*k+j, 0)))*x[k]
                                       for k in I))
    def matrix(terms, degree):
        out = []
        for term in terms:
            for component in term:
                p = sp.Poly(component, *x)
                out.append([p.coeff_monomial(sp.prod(x[j] for j in m))
                            for m in monomials(degree)])
        return sp.Matrix(out)
    def syzygies(m, degree):
        vectors = [m[:, j]*sp.prod(x[k] for k in v)
                   for j in range(m.cols) for v in monomials(degree)]
        return sp.Matrix.hstack(*(matrix([z], degree+1).T.vec() for z in vectors))
    u, v = syzygies(a, 2).nullspace()
    mons = sp.Matrix([x[i]*x[j] for i, j in monomials(2)])
    q = sp.Matrix.hstack(*[b.reshape(6, 10)*mons for b in [u, v]])
    assert (a*q).expand() == sp.zeros(4, 2)
    assert matrix([q[:, 0], q[:, 1]], 2).rank() == 6
    rows = [sp.Matrix([sp.expand(x[k]*q[j, i]) for i in (0, 1)])
            for j in range(6) for k in I]
    assert sp.Matrix.hstack(*(matrix([z], 3).T.vec() for z in rows)).rank() == 20
    scale = None
    for i, j in combinations(range(6), 2):
        det = sp.expand((-1)**(i+j)*a[:, [k for k in range(6) if k not in (i, j)]].det())
        minor = sp.expand(q[[i, j], :].det())
        if scale is None and det:
            scale = sp.cancel(minor/det)
            assert scale and scale.is_Rational
        assert sp.expand(minor - (scale or 0)*det) == 0
    assert scale is not None


def main():
    assert __debug__
    assert recognize(sp.zeros(16), profile=True) == "outside-X"
    assert recognize(singular_extension(), profile=True) == "failed-point-fibers"
    quantum = [[1, 3, 5, 7], [1, 1, 11, 13], [1, 1, 1, 17], [1]*4]
    pencil_identity([sparse(v) for v in skew(quantum).columnspace()])
    plane = [[1]*4 for _ in I]
    for i in range(3):
        plane[i][3] = i+2
    for w, expected in [
            (binary_sample(False), {"dimension": 0, "length": 20}),
            (symmetric_sample(), {"dimension": 0, "length": 20}),
            (skew(quantum), degree_data(6, 3)),
            (change(skew(quantum)), degree_data(6, 3)),
            (skew(plane), {"dimension": 2, "surface_degree": 1}),
            (skew([[1]*4 for _ in I]), {"dimension": 3})]:
        assert recognize(w, profile=True) == expected
        check_edge([sparse(v) for v in w.columnspace()], expected)
    for d in range(1, 5):
        check_edge(graph_edges(d), degree_data(d, int(d == 4)))
    check_edge(quintic(), degree_data(5, 1))
    check_edge(septic(), degree_data(7, 5))


if __name__ == "__main__":
    main()
