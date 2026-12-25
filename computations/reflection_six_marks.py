"""Six period marks for translations of order four on an elliptic curve."""
from itertools import product
from math import lcm


class SixMarks:
    """Finite examples in E[N] with eta=(N/order,0)."""
    def __init__(self, order):
        self.n = lcm(4, 2*order)
        self.step = self.n//order
        self.two = list(product((0, self.n//2), repeat=2))
        self.torsion = list(product((0, self.step//2), (0, self.n//2)))
        self.kernels = [None] + [
            (i, j) for i, j in product(range(0, self.n, self.n//4), repeat=2)
            if (i, j) not in self.two and (i, j) < (-i % self.n, -j % self.n)]
        self.halves = [((-self.step//2+b) % self.n, c) for b, c in self.two]

    def mod(self, v):
        return v[0] % self.step, v[1] % self.n

    def add(self, *points):
        return self.mod(tuple(map(sum, zip(*points))))

    def neg(self, v):
        return self.mod((-v[0], -v[1]))

    def signed(self, v):
        return min(v, self.neg(v))

    def marks(self, gen, ell):
        l = self.mod(ell)
        if gen is None:
            return [self.add(v, t) for v in self.two[1:] for t in [(0, 0), l]]
        a = self.mod(gen)
        s = self.add(a, a)
        return [(0, 0), s, l, self.add(s, l), a, self.add(l, self.neg(a))]

    def key(self, gen, ell):
        marks = self.marks(gen, ell)
        return min(tuple(sorted(self.signed(self.add(v, t)) for v in marks))
                   for t in self.torsion)

    def groups(self):
        result = {}
        for g, h in product(self.kernels, self.halves):
            result.setdefault(self.key(g, h), []).append((g, h))
        return result


if __name__ == "__main__":
    for m in range(2, 13):
        model = SixMarks(m)
        print(m, sorted(map(len, model.groups().values())))
