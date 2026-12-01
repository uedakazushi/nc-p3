"""Exact characteristic-zero elimination of the three remaining projective directions."""
from collections import Counter
from itertools import combinations, product

from sympy import QQ
from sympy.polys.rings import ring

RING, T, U, V, S = ring("t,u,v,s", QQ)
ONE, ZERO = RING.one, RING.zero


class PolynomialElimination:
    """Sparse elimination in the fraction field; optionally record specialization exceptions."""

    def __init__(self, track=False, one=ONE, shuffle=None):
        self.one = one
        self.zero = one-one
        self.shuffle = shuffle
        self.track = track
        self.factors = set()

    def record(self, value):
        if self.track and not value.is_ground:
            self.factors.update(f.monic() for f, _ in value.factor_list()[1])

    def primitive(self, row):
        row = {k: v for k, v in row.items() if v}
        if not row:
            return row
        values = iter(row.values())
        divisor = next(values)
        for value in values:
            if divisor == self.one:
                break
            divisor = divisor.gcd(value)
        if divisor != self.one:
            self.record(divisor)
            row = {k: value//divisor for k, value in row.items()}
        return row

    def clear(self, row, pivot, j):
        if j not in row:
            return row
        a, b = pivot[j], row[j]
        common = a.gcd(b)
        a, b = a//common, b//common
        return self.primitive({k: a*row.get(k, self.zero)-b*pivot.get(k, self.zero)
                               for k in row.keys() | pivot.keys()})

    def echelon(self, rows):
        active = [self.primitive(row) for row in rows if any(row.values())]
        if self.shuffle is not None:
            self.shuffle(active)
        selected = []
        while active:
            counts = Counter(j for row in active for j in row)

            def cost(pair):
                i, j = pair
                return ((len(active[i])-1)*(counts[j]-1), len(active[i][j]), len(active[i]))

            i, j = min(((i, j) for i, row in enumerate(active) for j in row), key=cost)
            row = active.pop(i)
            self.record(row[j])
            selected.append((row, j))
            active = [v for other in active if (v := self.clear(other, row, j))]
        return selected

    def kernel(self, rows, width):
        pivots = self.echelon(rows)
        free = sorted(set(range(width)) - {j for _, j in pivots})
        result = []
        for f in free:
            vector = {f: self.one}
            for row, j in reversed(pivots):
                value = sum((a*vector.get(k, self.zero) for k, a in row.items()), self.zero)
                if value:
                    common = row[j].gcd(value)
                    vector = {k: a*(row[j]//common) for k, a in vector.items()}
                    vector[j] = -(value//common)
                    vector = self.primitive(vector)
            result.append(vector)
        return result


def systems(cone, t, u, second_scale=None):
    one = t-t+1
    zero = one-one
    if second_scale is None:
        second_scale = one
    def terms(k, order):
        return [(i, j) for j in range(k+1) for i in range(2*(k-j)+1 if cone else k+1)
                if order <= i+j <= 2*k-order]

    def at_third(key):
        return int(not cone or key[1] == 0)

    def through_third(section, pivot):
        value = sum((a*at_third(k) for k, a in section.items()), zero)
        section[pivot] = section.get(pivot, zero)-value
        return {k: a for k, a in section.items() if a}

    terms_h = terms(3, 2)
    pivot = next(k for k in terms_h if at_third(k))
    h = [through_third({k: one}, pivot) for k in terms_h if k != pivot]
    middle = [k for k in terms(2, 1) if sum(k) == 2]
    pivot = next(k for k in middle if at_third(k))
    y = [through_third({k: one}, pivot) for k in middle if k != pivot]
    y += [through_third({(1, 0): -t, (0, 1): one}, pivot),
          through_third({((3, 0) if cone else (1, 2)): -u, (2, 1): second_scale}, pivot)]
    assert len(y) == 4 and len(h) == 9
    return h, y


def koszul_rows(h, y):
    one = next(iter(h[0].values()))**0
    zero = one-one
    pairs = list(combinations(range(len(h)), 2))
    rows = {}
    for a, f in enumerate(y):
        for r, (i, j) in enumerate(pairs):
            for component, idx, sign in [(i, j, 1), (j, i, -1)]:
                for (p, q), b in f.items():
                    for (k, l), z in h[idx].items():
                        row = rows.setdefault((component, p+k, q+l), {})
                        column = a*len(pairs)+r
                        row[column] = row.get(column, zero)+b*z*sign
    return list(rows.values())


def contractions(h, cone, t, u, second_scale=None):
    one = t-t+1
    zero = one-one
    if second_scale is None:
        second_scale = one
    jets = [[sum((z*(i if not cone else i*int(j == 0)) for (i, j), z in f.items()), zero) for f in h],
            [sum((z*(j if not cone else int(j == 1)) for (i, j), z in f.items()), zero) for f in h]]
    for order, direction, scale in [(2, t, one), (4, u, second_scale)]:
        for weights in [(2*scale, direction, zero), (zero, scale, 2*direction)]:
            jet = [sum((z*weights[j if order == 2 or cone else 3-j] for (i, j), z in f.items()
                        if i+j == order), zero) for f in h]
            jets.append(jet)
    return jets


def pencils(h, jets, vectors, algebra):
    one = algebra.one
    zero = one-one
    pairs = list(combinations(range(len(h)), 2))
    size = len(vectors)
    result = []
    for axis in range(3):
        block = []
        for a in range(4):
            for component in range(len(h)):
                row = {}
                for side, jet in enumerate(jets[2*axis:2*axis+2]):
                    for col, vector in enumerate(vectors):
                        value = sum(((jet[j] if component == i else -jet[i])*vector.get(a*len(pairs)+k, zero)
                                     for k, (i, j) in enumerate(pairs) if component in (i, j)), zero)
                        if value:
                            row[side*size+col] = value
                block.append(row)
        result.append([row for row, _ in algebra.echelon(block)])
    return result


def certificate(cone, t, u, algebra):
    one = algebra.one
    zero = one-one
    h, y = systems(cone, t, u)
    vectors = algebra.kernel(koszul_rows(h, y), 4*36)
    assert len(vectors) == 18
    blocks = pencils(h, contractions(h, cone, t, u), vectors, algebra)
    size = len(vectors)
    indices = list(product(range(2), repeat=3))
    rows = []
    for axis, block in enumerate(blocks):
        for base in indices:
            if base[axis]:
                continue
            target = list(base)
            target[axis] = 1
            offsets = [size*indices.index(base), size*indices.index(tuple(target))]
            rows.extend({offsets[k//size]+k % size: v for k, v in line.items()} for line in block)
    basis = algebra.echelon(rows)
    assert len(basis) == 112
    for s in (0, 1):
        for col in range(size):
            row = {size*indices.index((s, i, j))+col: a*b
                   for i, a in enumerate((-t, one)) for j, b in enumerate((-u, one)) if a*b}
            for pivot, k in basis:
                row = algebra.clear(row, pivot, k)
            assert not row


def aligned(cone):
    # Smooth slopes t,1/t (homogeneous second direction [t:1]); on the cone both are 1.
    algebra = PolynomialElimination()
    t = ONE if cone else T
    scale = ONE if cone else T
    h, y = systems(cone, t, ONE, scale)
    vectors = algebra.kernel(koszul_rows(h, y), 4*36)
    assert len(vectors) == 19
    blocks = pencils(h, contractions(h, cone, t, ONE, scale), vectors, algebra)
    size = len(vectors)
    rows = [{j: row.get(j, ZERO)+parameter*row.get(j+size, ZERO) for j in range(size)}
            for block, parameter in zip(blocks, (S, U, V)) for row in block]
    assert len(algebra.echelon(rows)) == 17


def verify():
    certificate(False, T, U, PolynomialElimination())
    certificate(False, ZERO, ZERO, PolynomialElimination())
    algebra = PolynomialElimination(track=True)
    certificate(True, ONE, U, algebra)
    extra = set()
    for f in algebra.factors:
        assert f.degree(T) == 0 and f.degree(U) == 1
        root = -f.get((0, 0, 0, 0), QQ.zero)/f[(0, 1, 0, 0)]
        if root not in (0, 1):
            extra.add(root)
    for root in sorted(extra):
        certificate(True, ONE, RING(root), PolynomialElimination())
    aligned(False)
    aligned(True)
    print("All three projective directions eliminated exactly; cone nonalignment exhausted, aligned generic dimension two.")


if __name__ == "__main__":
    verify()
