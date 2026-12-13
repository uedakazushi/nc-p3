"""Positive half-turn at a simple fixed mark, over Q(a,b,c).

All homogeneous alternating Jordan chains on a 3+3 space.  The two arrows
are interchangeable.  Pivot denominators are checked over the entire
stratum, including the metric degeneration used for the dimension bound.
"""
from itertools import combinations_with_replacement, product
from sympy import Matrix, Poly, eye, factor, symbols, zeros

pairs = list(combinations_with_replacement(range(3), 2))
x = Matrix(symbols('x:3'))
y = Matrix(symbols('y:3'))
eigen = symbols('a b c')


def types():
    # Dimensions of the invertible part, followed by alternating strings.
    for size in range(4):
        rest = 6 - 2 * size
        strings = [(i, n) for i in range(2) for n in range(1, rest+1)]
        for num in range(rest+1):
            for chains in combinations_with_replacement(strings, num):
                if sum(n for i, n in chains) != rest:
                    continue
                if sum((-1)**i for i, n in chains if n % 2):
                    continue
                if chains > tuple(sorted((1-i, n) for i, n in chains)):
                    continue
                if len(chains) - sum(i for i, n in chains) > 2 or sum(i for i, n in chains) > 2:
                    continue  # one arrow zero
                for blocks in [(), (1,), (2,), (1, 1), (3,), (1, 2), (1, 1, 1)]:
                    if sum(blocks) != size:
                        continue
                    for labels in product(range(len(blocks)), repeat=len(blocks)):
                        if any(k > 1+max(labels[:i], default=-1) for i, k in enumerate(labels)):
                            continue
                        if labels == (0, 1, 1) or labels == (0, 1, 0):
                            continue  # same as (0,0,1)
                        A, B = zeros(3), zeros(3)
                        idx = 0
                        for length, label in zip(blocks, labels):
                            for j in range(length):
                                A[idx, idx] = 1
                                B[idx, idx] = eigen[label]
                                if j:
                                    B[idx-1, idx] = 1
                                idx += 1
                        ends = [size]*2
                        for start, n in chains:
                            for j in range(n):
                                side = (start+j) % 2
                                if j:
                                    (A, B)[side][ends[1-side]-1, ends[side]] = 1
                                ends[side] += 1
                        assert ends == [3, 3]
                        yield A, B, blocks, labels, chains


def equations(A, B):
    rows = []
    for i, C in enumerate((A, B)):
        z = (x, y)[i]
        p, q = (z, C*z) if not i else (C*z, z)
        polys = [Poly(p[a]*p[b]*q[c]*q[d], *z) for a, b in pairs for c, d in pairs]
        for exp in sorted(set(e for f in polys for e in f.monoms())):
            rows.append([f.coeff_monomial(exp) for f in polys])
        kernel = C.nullspace()  # coordinate vectors for these representatives
        for v in kernel:
            assert sum(t != 0 for t in v) == 1
        for v, w in combinations_with_replacement(kernel, 2):
            for j in range(6):
                row = Matrix([v[a]*w[b]+w[a]*v[b] for a, b in pairs])*eye(6)[j, :]
                rows.append(list(row.T if i else row))
    return Matrix(rows)


def unit(p):
    num, den = factor(p).as_numer_denom()
    for f in num, den:
        assert f != 0
        for term in factor(f).as_ordered_factors():
            assert term.is_number or any(term.as_base_exp()[0] in (a, a-b) for a in eigen for b in eigen), term


def pivots(M, order):
    rows = [list(row) for row in M.tolist()]
    used = []
    for j in order:
        i = next((i for i, r in enumerate(rows) if r[j] != 0), None)
        if i is None:
            continue
        v = rows.pop(i)
        unit(v[j])
        used.append(j)
        nz = [k for k, t in enumerate(v) if t != 0]
        for r in rows:
            if r[j] != 0:
                s = r[j]/v[j]
                for k in nz:
                    r[k] = factor(r[k]-s*v[k])
    return used


def path_forest(edges, need, start=0, degrees=(0,)*12, comp=tuple(range(12))):
    if need <= 0:
        return []
    for j in range(start, len(edges)-need+1):
        a, b = divmod(edges[j], 6)
        b += 6
        if degrees[a] >= 2 or degrees[b] >= 2 or comp[a] == comp[b]:
            continue
        d = list(degrees)
        d[a] += 1
        d[b] += 1
        c = tuple(comp[a] if z == comp[b] else z for z in comp)
        t = path_forest(edges, need-1, j+1, d, c)
        if t is not None:
            return [(a, b-6)] + t
    return None


def main():
    D = Matrix(3, 3, symbols('d:9'))
    E = Matrix(3, 3, symbols('e:9'))
    # Jordan centralizers have constant dimension on each stratum.
    counts = [0]*4
    for A, B, blocks, labels, chains in types():
        counts[sum(blocks)] += 1
        C = Matrix(list(E*A-A*D)+list(D*B-B*E)).jacobian(list(D)+list(E))
        c = 18-C.subs(dict(zip(eigen, (1, 2, 3)))).rank()-len(set(labels))
        assert A.rank() == 3-sum(i == 0 for i, _ in chains)
        assert B.rank() == 3-sum(i == 1 for i, _ in chains)
        lost = 3*sum(arrow.rank() == 1 for arrow in (A, B))
        M = equations(A, B)
        weights = [
            [0, 6, 12, 18, 24, 30, 0, 1, 2, 3, 4, 5],
            [2201, 9325, 1033, 4179, 1931, 8117, 7364, 7737, 6219, 3439, 1537, 7993],
        ]
        for k, w in enumerate(weights):
            degrees = [w[i//6]+w[i%6+6] for i in range(36)]
            assert len(set(degrees)) == 36
            order = sorted(range(36), key=degrees.__getitem__)
            ps = pivots(M, order[::-1])
            free = [i for i in order if i not in ps]
            need = len(free)+lost-3-c
            forest = path_forest(free, need)
            if forest is not None:
                break
        print(blocks, labels, chains, c, len(free), need, k, forest, flush=True)
        assert forest is not None
    assert counts == [11, 6, 6, 6]
    print("PASS over Q(a,b,c):", counts)


if __name__ == '__main__':
    main()
