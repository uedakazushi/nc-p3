"""Two normal shift maps on the generic negative component over Q(a,b,c,d,z)."""
from itertools import product

import sympy as sp

from flint_rational_function import rational_function_field
from verify_klein_elliptic_completion import gram_twist

F = rational_function_field(('a', 'b', 'c', 'd', 'z'))
K = range(4)
K16 = range(16)


def echelon(rows):
    pivots = {}
    for row in rows:
        for j in range(len(row)):
            value = row[j]
            if not value:
                continue
            if j not in pivots:
                pivots[j] = [x/value for x in row]
                break
            row = [x-value*y for x, y in zip(row, pivots[j])]
    return pivots


def relations():
    a, b, c, d, z = sp.symbols('a b c d z')
    A = sp.Matrix([[a, b], [c, d]])
    w, _, rev = gram_twist(A, -A, z, -sp.S.One)
    result = []
    for i, cut in enumerate((w, rev, w.T, rev.T)):
        basis = []
        for color in K:
            rows = [[F.from_sympy(cut[4*(u^color)+u if i % 2 else 4*u+(u^color), 4*v+(v^color)])
                     for u in K] for v in K]
            block = echelon(rows)
            assert len(block) == (2 if color < 2 else 1)
            if color >= 2:
                assert next(iter(block.values()))[3]
            basis += [(color, row) for row in block.values()]
        for v, u in product(range(16), repeat=2):
            if v//4 ^ v%4 ^ u//4 ^ u%4:
                assert cut[v, u] == 0
        result.append(basis)
    return result


def quotient(edges, i, h):
    # Words of total color h are indexed by their first two letters.
    rows = []
    for k in (i, (i+1) % 4):
        for color, r in edges[k]:
            out = [F.zero]*16
            for u in K:
                pos = 4*u+(color^u) if k == i else 4*(color^h)+u
                out[pos] = r[u]
            rows.append(out)
    p = echelon(rows)
    assert len(p) == 11
    images = [[F.one if u == v else F.zero for v in K16] for u in K16]
    for u, row in sorted(p.items(), reverse=True):
        images[u] = [-sum((row[t]*images[t][j] for t in range(u+1, 16)), F.zero)
                     for j in K16]
    return images


def check_curve():
    # Nonvanishing on the generic curve by one specialization of the
    # coefficient of X0 X1 X2^2 in the remainder by the two monic quadrics.
    from verify_negative_component_point_graph import evaluation, quadrics, sample, x
    E = evaluation().subs(sample)
    I = sp.groebner([f.subs(sample) for f in quadrics(False)], *x, domain=sp.QQ)
    A = sp.Matrix([[5, 2], [3, 7]])
    rev = gram_twist(A, -A, sp.Integer(3), -sp.S.One)[2]
    r = rev[:, 0].reshape(4, 4).T
    assert r == sp.diag(5, -3, 1, 3)
    y = sp.Matrix([(-1)**j * E.extract(range(3), [i for i in K if i != j]).det() for j in K])
    for sign, expected in ((1, 42), (-1, 100)):
        f = (y.T*r*sp.diag(1, 1, sign, sign)*sp.Matrix(x))[0]
        remainder = sp.Poly(I.reduce(f.expand())[1], *x)
        assert remainder.coeff_monomial(x[0]*x[1]*x[2]**2) == expected
    print('QQ: elliptic remainders 42 and 100')


def main():
    check_curve()
    edges = relations()
    images = {(i, h): quotient(edges, i, h) for i, h in product(K, K)}
    for b in (0, 1):
        def g(i, j):
            return j^(i % 2), (-1 if (b^(i//2)) and j >= 2 else 1)

        for i in K:
            # Check the shift directly on the original relation spaces.
            for color, r in edges[(i+2) % 4]:
                data = [F.zero]*4
                for u in K:
                    m, s = g(i, u)
                    n, t = g((i+1) % 4, u^color)
                    data[m] = r[u]*(s*t)
                target = [row for c, row in edges[i] if c == (color^1)]
                assert len(echelon(target+[data])) == len(target)
        rows = []
        for i, j in product(K, K):
            h = 2 ^ b ^ (i//2)
            k, sign = g(i, j)
            q = images[i, h^j]
            for t in K16:
                row = [F.zero]*12
                for u in range(3):
                    row[3*i+u] = q[4*u+(u^h)][t]
                    row[3*((i+1) % 4)+u] = q[4*k+u][t]*(sign if i == 3 else -sign)
                rows.append(row)
        p = echelon(rows)
        assert len(p) == 11
        sol = [F.zero if j in p else F.one for j in range(12)]
        for i, row in sorted(p.items(), reverse=True):
            sol[i] = -sum((row[j]*sol[j] for j in range(i+1, 12)), F.zero)
        assert all(any(sol[3*i:3*i+3]) for i in K)
        assert all(not sum((v*w for v, w in zip(row, sol)), F.zero) for row in rows)
        print('QQ(a,b,c,d,z): shift', b, 'rank 11, all four blocks nonzero')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    main()
