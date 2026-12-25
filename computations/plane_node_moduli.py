"""Simultaneous orbits of the 80 and 96 markings above the one-node divisor."""
from math import factorial
from plane_node_ruling import ALL, ODD_SURFACE, SIX


def rational(u, w, a, b, t):
    return (u/(1+w), (a+b)/t, (w-1)/(w+1), (t-1)/(t+1), (a-b)/t)


def action(triple, sign, i, j, flip=0):
    def apply(mask):
        d = ((mask >> i) ^ (mask >> j)) & 1
        return mask ^ ((d << i) | (d << j))

    tri, first = triple
    tri = apply(tri)
    first = apply(first) ^ (tri & flip)
    signs, index = sign
    signs = apply(signs) ^ flip
    return ((tri, min(first, tri ^ first)),
            (min(signs, 63 ^ signs), apply(index)))


def orbits():
    first = [(m, a) for m in ALL if m.bit_count() == 3
             for a in ALL if a & m == a and a < (a ^ m)]
    second = [(a, 1 << i) for a in ODD_SURFACE if a < 32 for i in SIX]
    pairs = {(x, y) for x in first for y in second}
    sizes = []
    while pairs:
        stack = [pairs.pop()]
        size = 0
        while stack:
            x, y = stack.pop()
            size += 1
            for gen in [(i, i+1, 0) for i in range(5)]+[(0, 0, 3)]:
                z = action(x, y, *gen)
                if z in pairs:
                    pairs.remove(z)
                    stack.append(z)
        sizes.append(size)
    return len(first), len(second), sorted(sizes)


if __name__ == "__main__":
    print("monodromy order", factorial(6)*16)
    print("two degrees and simultaneous orbit sizes", orbits())
