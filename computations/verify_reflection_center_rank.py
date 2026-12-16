"""Nodal reflection pencils over QQ and its dual numbers."""
from itertools import product
from math import comb

from finite_rank_recognition import I, ONE, add, reduction, sparse


def pencil(b):
    # Gluing constants are 2 and b. Discard 2b+t^8 and t.
    def sections(a):
        return [{0: a, 4: 1}, {1: 1}, {2: 1}, {3: 1}]

    rows = [[sum(u[r]*v[s] for r in u for s in v if r+s == n)
             for u in sections(2) for v in sections(b)] for n in range(2, 8)]
    transposed = [[v[4*j+i] for i, j in product(I, repeat=2)] for v in rows]
    return [list(map(sparse, rows)), list(map(sparse, transposed))]*2


def evaluate(b, tangent):
    # Work over QQ with two blocks, constant and epsilon, epsilon^2=0.
    edges = pencil(b)
    shifted = pencil(b+int(tangent))
    bases = [[[()]] for _ in I]
    steps = [[None] for _ in I]
    for n in range(1, 6):
        size = 4*comb(n+2, 3)
        for p in I:
            old = bases[p][-1]
            rows = []
            if n >= 2:
                q = (p+n-2) % 4
                prefix = len(bases[p][-2])
                for rel, other in zip(edges[q], shifted[q]):
                    delta = dict(other)
                    add(delta, rel, -ONE)  # exact derivative, entries affine in b
                    for j in range(2*prefix):
                        row = {}
                        for r, h in [(rel, j), (delta, j+prefix)]:
                            if h >= 2*prefix:
                                continue
                            for k, c in r.items():
                                a, last = divmod(k, 4)
                                image = steps[p][-1][4*h+a]
                                add(row, {4*l+last: v for l, v in image.items()}, c)
                        rows.append(row)
            free, proj = reduction(rows, 2*size)
            dim = comb(n+3, 3)
            assert len(free) == 2*dim
            assert free[dim:] == [i+size for i in free[:dim]]
            bases[p].append([old[i//4]+(i % 4,) for i in free[:dim]])
            steps[p].append(proj)

    columns = [(block, p, w) for block in range(2) for p in I for w in bases[p][4]]
    rows = {}
    for j, (block, p, w) in enumerate(columns):
        for i in I:
            for q, word, sign in [(p, w+(i,), 1), ((p-1) % 4, (i,)+w, -1)]:
                row = {block: ONE}
                for n, a in enumerate(word, 1):
                    nxt = {}
                    for h, v in row.items():
                        add(nxt, steps[q][n][4*h+a], v)
                    row = nxt
                for h, c in row.items():
                    rows.setdefault((q, i, h), {})[j] = sign*c
    free, _ = reduction(rows.values(), len(columns))
    print("b, derivative, kernel over QQ:", b, int(tangent), len(free))
    return len(free)


if __name__ == "__main__":
    assert evaluate(3, False) == 6
    assert evaluate(-2, False) == 10
    assert evaluate(-2, True) == 8
    print("PASS: nodal pencils, quartic centers 3 and 5, liftable subspace 3")
