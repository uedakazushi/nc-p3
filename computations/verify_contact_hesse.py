"""Nine Hurwitz classes for the Hesse pencil of flexes.

A permutation is a byte string listing the images of 3*x+y in order.
Products act on the left.  No sampling or external tables are used.
"""

from itertools import product


POINTS = tuple(product(range(3), repeat=2))
IDENTITY = bytes(range(9))


def mul(g, h):
    return h.translate(g + bytes(247))


def inv(g):
    return bytes(g.index(k) for k in range(9))


def conj(g, h):
    return mul(g, mul(h, inv(g)))


def affine(a, b, c, d, r, s):
    return bytes(3 * ((a*x + b*y + r) % 3) + (c*x + d*y + s) % 3
                 for x, y in POINTS)


def group(generators):
    queue = [IDENTITY]
    seen = {IDENTITY}
    for h in queue:
        for g in generators:
            p = mul(g, h)
            if p not in seen:
                queue.append(p)
                seen.add(p)
    return seen


ASL = {affine(a, b, c, d, r, s)
       for a, b, c, d, r, s in product(range(3), repeat=6)
       if (a*d - b*c) % 3 == 1}
T = affine(1, 1, 0, 1, 0, 0)
CENTRALIZER = {g for g in ASL if mul(g, T) == mul(T, g)}
POSITIVE = {conj(g, T) for g in ASL}


def canonical(row):
    return min(tuple(conj(g, x) for x in row) for g in CENTRALIZER)


def classes():
    rows = set()
    for a, b, c in product(POSITIVE, repeat=3):
        d = mul(inv(mul(a, mul(b, c))), T)
        if d in POSITIVE and group((a, b, c, d)) == ASL:
            rows.add(canonical((a, b, c, d)))
    return sorted(rows)


def switch(row, i):
    a, b = row[i:i+2]
    return canonical(row[:i] + (b, conj(inv(b), a)) + row[i+2:])


def braids(rows):
    return [bytes(rows.index(switch(v, i)) for v in rows) for i in range(3)]


if __name__ == "__main__":
    representatives = classes()
    print("Number of classes", len(representatives))
    for braid in braids(representatives):
        print(list(braid))
