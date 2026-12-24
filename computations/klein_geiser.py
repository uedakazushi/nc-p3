"""Seven-point flows with Klein branch curve. Integer matrices and exact ranks."""

from collections import Counter
from itertools import combinations, permutations

from sympy import Matrix, Poly, eye, rem, symbols


def klein(a, b, c):
    return a**3*b + b**3*c + c**3*a


def check_involution():
    a, b, c, t = symbols('a b c t')
    cyclo = sum(t**i for i in range(7))
    u, v, w = [t**i - t**(7-i) for i in (1, 2, 4)]
    m = Matrix([[u, v, w], [v, w, u], [w, u, v]])
    assert all(rem(p, cyclo, t) == 0 for p in m**2+7*eye(3))
    f = Poly(klein(*m*Matrix([a, b, c]))-49*klein(a, b, c), a, b, c)
    assert all(rem(p, cyclo, t) == 0 for p in f.coeffs())


def bitangents(p, t):
    """Specialize the 28 labelled lines using a seventh root in F_p."""
    assert pow(t, 7, p) == 1 and t != 1
    def point(v):
        k = next(x for x in v if x % p)
        return tuple(x*pow(int(k), -1, p) % p for x in v)

    def derivative(x, y, z):
        return Matrix([[-2*x*y, -x*x, 3*z*z],
                       [3*x*x, -2*y*z, -y*y],
                       [-z*z, 3*y*y, -2*x*z]])

    pts = [Matrix([1, t**i % p, pow(t, -2*i, p)]) for i in range(7)]
    lines = list(pts)
    for v, w in combinations(pts, 2):
        a = derivative(*v)*w
        b = derivative(*w)*v
        lines.append(a.cross(b))
    idx = {point(v): i for i, v in enumerate(lines)}
    assert len(idx) == 28
    u, v, w = [(t**i-t**(7-i)) % p for i in (1, 2, 4)]
    # On line coefficients use the inverse transpose of each automorphism.
    # D^{-1}, C and M represent the same generated group as D, C and M.
    generators = [
        Matrix.diag(1, pow(t, -1, p), t**2),
        Matrix([[0, 1, 0], [0, 0, 1], [1, 0, 0]]),
        Matrix([[u, v, w], [v, w, u], [w, u, v]]),
    ]
    return [tuple(idx[point(g*x)] for x in lines) for g in generators]


def compose(g, h):
    return tuple(g[i] for i in h)


def group(gens):
    start = tuple(range(len(gens[0])))
    queue = [start]
    seen = {start}
    for g in queue:
        for h in gens:
            gh = compose(g, h)
            if gh not in seen:
                queue.append(gh)
                seen.add(gh)
    return seen


def systems():
    """A root lattice calculation with representatives of blow-down classes."""
    coeffs = [(1, (0,)*7), (2, (1,)*3+(0,)*4),
              (3, (2,)+(1,)*4+(0,)*2), (4, (3,)+(1,)*6),
              (4, (2,)*3+(1,)*3+(0,))]
    ans = []
    for d, exps in coeffs:
        for e in sorted(set(permutations(exps))):
            ht = [*e, *(d-i-j for i, j in combinations(e, 2))]
            # Either the chosen exceptional curve or its Geiser conjugate.
            system = tuple(i for i, v in enumerate(ht) if v in (0, 3))
            assert len(system) == 7
            ans.append(system)
    assert len(set(ans)) == 288
    return ans


def order(g):
    v = g
    j = 1
    while v != tuple(range(len(v))):
        v = compose(g, v)
        j += 1
    return j


def orbits(gens):
    G = group(gens)
    remaining = set(systems())
    def image(g, S):
        return tuple(sorted(g[i] for i in S))
    out = []
    while remaining:
        a = min(remaining)
        orbit = {image(g, a) for g in G}
        stab = {g for g in G if image(g, a) == a}
        assert orbit <= remaining and len(G) == len(orbit)*len(stab)
        remaining -= orbit
        out.append((a, len(orbit), len(stab), sorted(Counter(map(order, stab)).items())))
    return out


def conjugation(gens, rows):
    labels = [(i,) for i in range(7)] + list(combinations(range(7), 2))
    bar = tuple(labels.index(tuple(sorted(-i % 7 for i in label))) for label in labels)
    owner = {tuple(sorted(g[i] for i in first)): r
             for r, (first, *_) in enumerate(rows) for g in group(gens)}
    return [owner[tuple(sorted(bar[i] for i in first))] for first, *_ in rows]


if __name__ == "__main__":
    check_involution()
    gens = bitangents(29, 16)
    print("group order:", len(group(gens)))
    for g in gens:
        print(g)
    assert len(group(gens[:2])) == 21
    assert len(group(gens)) == 168
    rows = orbits(gens)
    assert [row[1] for row in rows] == [8, 168, 56, 56]
    assert conjugation(gens, rows) == [0, 1, 3, 2]
    print("conjugation:", conjugation(gens, rows))
    for row in rows:
        print(*row)
