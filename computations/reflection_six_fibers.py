"""Quotient the six-mark lists by the actual identifications of pencils."""
from collections import defaultdict
from itertools import product

from reflection_six_marks import SixMarks


def fibers(order, extra=False):
    model = SixMarks(order)
    n = model.n
    if extra and order not in (2, 3):
        raise ValueError("extra action requires two or three")
    length = order if extra else 1

    def unit(v):
        if v is None:
            return None
        # Trace 0 or -1, determinant 1, and fixes eta=(n/order,0).
        a, b = v
        return ((a-b) % n, (order*a+(1-order)*b) % n)

    def orbit(gen, point):
        for _ in range(length):
            yield gen, point
            gen, point = unit(gen), unit(point)

    def canonical(gen, point):
        for g, h in orbit(gen, point):
            shift = g if g else (0, 0)
            for i, j in product(range(2), range(2 if order == 2 else 1)):
                u = (h[0]+2*i*shift[0]+j*model.step) % n
                v = (h[1]+2*i*shift[1]) % n
                k = (0, 0) if g is None else min(g, tuple(-x % n for x in g))
                yield k, (u, v)

    out = defaultdict(set)
    for g, h in product(model.kernels, model.halves):
        key = min(model.key(a, b) for a, b in orbit(g, h))
        out[key].add(min(canonical(g, h)))
    return sorted((len(classes) for classes in out.values()), reverse=True)


if __name__ == "__main__":
    for order in (2, 3, 4, 5, 6, 8, 10):
        print(order, fibers(order))
    for order in (2, 3):
        print("extra", order, fibers(order, True))
