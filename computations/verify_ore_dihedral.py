"""Deck action on three rational coordinates and monodromy of the 27 lines."""
from collections import Counter
from itertools import permutations, product

from sympy import cancel, symbols

V = range(16)
DIRECTIONS = (3, 12)
PLANES = (0, 3, 12, 15)
LETTERS = tuple(range(4))


def flip_residues():
    a, b, t = symbols("a b t")
    k = a*(t-b*b)/(b*(t-a*a))
    K = k + 1/k
    M = 2-4*(t-a*b)**2/((t-a*a)*(t-b*b))
    E = M.subs(b, -b)

    def f(c):
        return (c-2)/(c+2)

    return (cancel(k.subs(b, -b) + k),
            cancel(E-(K*M+4)/(K+M)), cancel(f(E) - f(K)*f(M)))


def orbit():
    x, y, z = symbols("x y z")
    p = x, y, z
    ans = []
    for _ in range(4):
        ans.append(p)
        a, b, c = p
        q = cancel(1/a), cancel(1/b), cancel(a*c)
        ans.append(q)
        p = q[0], q[2], q[1]
    assert p == (x, y, z)
    return ans


def permute(v, sigma):
    return sum(((v >> i) & 1) << j for i, j in enumerate(sigma))


def point(block, direction):
    return frozenset(frozenset((x, x ^ direction)) for x in block)


def representatives():
    return sorted({min(i ^ j for j in PLANES) for i in V})


def signs():
    return frozenset(tuple(sum(1 for j in mask if j != i) % 2 for i in range(5))
                     for mask in ({i for i in range(5) if (s >> i) & 1}
                                  for s in range(32)))


def monodromy():
    directions = set(DIRECTIONS)
    blocks = [tuple(i ^ j for j in PLANES) for i in representatives()]
    points = [point(block, d) for block, d in product(blocks, DIRECTIONS)]
    assert len(set(points)) == 8
    image = Counter()
    kernel = []
    for sigma, v in product(permutations(LETTERS), V):
        if permute(3, sigma) not in directions:
            continue
        action = tuple(permute(i, sigma) ^ v for i in V)
        perm = []
        for x in points:
            y = frozenset(frozenset(action[i] for i in pair) for pair in x)
            perm.append(points.index(y))
        image[tuple(perm)] += 1
        if perm == list(range(8)):
            kernel.append(action)
    assert all(all(f[f[i]] == i for i in V) for f in kernel)
    assert all(all(f[g[i]] == g[f[i]] for i in V) for f, g in product(kernel, repeat=2))
    return image


def cycle_type(perm):
    rest = set(range(len(perm)))
    lengths = []
    while rest:
        i = next(iter(rest))
        k = 0
        while i in rest:
            rest.remove(i)
            i = perm[i]
            k += 1
        lengths.append(k)
    return tuple(sorted(lengths))


if __name__ == "__main__":
    assert flip_residues() == (0, 0, 0)
    assert len(set(orbit())) == 8 and len(signs()) == 16
    group = monodromy()
    assert len(group) == 8 and set(group.values()) == {16}
    print("Cycle types on eight classes:", Counter(map(cycle_type, group)))
