"""Small exact linear systems in QQ[z]/q. Coefficients are FLINT polynomials."""
from itertools import product
from math import comb

from flint import fmpq, fmpq_mat, fmpq_poly

from finite_rank_recognition import Paths, add
from residue_center import CUT, directions

I = range(4)
J = range(3)
ZERO = fmpq_poly()
ONE = fmpq_poly([1])


def transpose(a):
    return list(zip(*a))


def sparse(a):
    return {i: x for i, x in enumerate(a) if x}


class Linear:
    """A field defined by a monic irreducible q. Row entries are reduced mod q."""

    def __init__(self, q):
        self.q = q
        self.degree = q.degree()

    def inverse(self, a):
        if a.degree() == 0:
            return fmpq_poly(1/a[0])
        d, b, _ = a.xgcd(self.q)
        if d.degree() != 0:
            raise ArithmeticError('Input must be a residue field')
        return b / d[0]

    def times(self, a, b):
        c = a*b
        return c if c.degree() < self.degree else c % self.q

    def add(self, row, other, scalar):
        if not scalar:
            return
        for k, v in other.items():
            w = row.get(k, ZERO) + self.times(v, scalar)
            if w:
                row[k] = w
            else:
                row.pop(k, None)

    def echelon(self, vectors):
        pivots = {}
        for vector in vectors:
            row = dict(vector)
            while row:
                i = min(row)
                if i in pivots:
                    self.add(row, pivots[i], -row[i])
                else:
                    c = self.inverse(row[i])
                    pivots[i] = {k: self.times(y, c) for k, y in row.items()}
                    break
        return pivots

    def quotient(self, rows, size):
        if size >= 30 and self.degree <= 3:
            return self._blocks(rows, size)
        pivots = self.echelon(rows)
        free = [i for i in range(size) if i not in pivots]
        images = {k: {j: ONE} for j, k in enumerate(free)}
        for i in sorted(pivots, reverse=True):
            coordinates = {}
            for k, x in pivots[i].items():
                if i != k:
                    self.add(coordinates, images[k], -x)
            images[i] = coordinates
        return free, images

    def _blocks(self, rows, size):
        """Restriction of scalars. Pivot columns occur in whole field blocks."""
        rows = list(rows)
        d = self.degree
        z = fmpq_poly([0, 1])
        a = fmpq_mat(d*len(rows), d*size)
        for i, row in enumerate(rows):
            for j, x in row.items():
                for k in range(d):
                    for b, c in enumerate(x):
                        a[d*i+k, d*j+b] = c
                    x = self.times(x, z)
        r, rank = a.rref()
        if rank % d:
            raise ArithmeticError('Invalid block rank')
        pivots = [next(j for j in range(size) if r[d*i, d*j]) for i in range(rank//d)]
        free = [i for i in range(size) if i not in pivots]
        images = {k: {j: ONE} for j, k in enumerate(free)}
        for i, p in enumerate(pivots):
            images[p] = {}
            for j, k in enumerate(free):
                x = fmpq_poly([-r[d*i, d*k+b] for b in range(d)])
                if x:
                    images[p][j] = x
        return free, images

    def kernel(self, rows, size):
        free, images = self.quotient(map(sparse, rows), size)
        return [[images[j].get(i, ZERO) for j in range(size)] for i in range(len(free))]


def pointed(rows, first, second, field):
    """Four-window over the residue field. Input edge at positions 1,2."""
    r = [[fmpq(str(x)) for x in row] for row in rows.tolist()]

    def edge(v):
        return [sum((x*a for x, a in zip(v, col) if a), ZERO) for col in transpose(r)]

    a = [[sum(first[i]*row[4*i+j] for i in I) for row in r] for j in I]
    b = [[sum(second[j]*row[4*i+j] for j in I) for row in r] for i in I]
    d1, d2 = field.kernel(a, 6), field.kernel(b, 6)
    if len(d1) != 3 or len(d2) != 3:
        return None
    u = [edge(v) for v in d1]
    v = [edge(w) for w in d2]
    left = field.kernel([[v[a][4*i+j] for a, i in product(J, I)] for j in I], 12)
    right = field.kernel([[u[b][4*i+j] for j, b in product(I, J)] for i in I], 12)
    if len(left) != 9 or len(right) != 9:
        return None

    # Remove the six independent changes of the two lifts in the 54 coordinates.
    lifts = [{18*a+3*k+b: d1[b][k] for b in J for k in range(6) if d1[b][k]} for a in J]
    lifts += [{18*a+3*k+b: d2[a][k] for a in J for k in range(6) if d2[a][k]} for b in J]
    removed = field.echelon(lifts)
    if len(removed) != 6:
        return None
    kept = [i for i in range(54) if i not in removed]

    def equations():
        for l in left:
            lr = [[sum((l[4*a+i]*row[4*i+j] for i in I), ZERO) for j in I]
                  for a in J for row in r]
            for y in right:
                yield [sum((lr[k//3][j]*y[3*j+k % 3] for j in I), ZERO) % field.q
                       for k in kept]

    line = field.kernel(equations(), 48)
    if len(line) != 1:
        return None
    z = [ZERO]*54
    for j, x in zip(kept, line[0]):
        z[j] = x
    top = [ZERO]*256
    for a in J:
        for ij in range(16):
            top[64*(a+1)+4*ij] = v[a][ij]
            top[4*ij+a+1] = u[a][ij]
        for b in J:
            for ij, value in enumerate(edge(z[18*a+b:18*(a+1):3])):
                top[64*(a+1)+4*ij+b+1] = value
    return top


def rotate(top):
    return [top[64*(i % 4)+i//4] for i in range(256)]


def rows_of(top, width):
    return (sparse(top[j:j+width]) for j in range(0, len(top), width))


def edges_of(top, field):
    edges = []
    for _ in I:
        pivots = field.echelon({j: top[16*j+k] for j in range(16) if top[16*j+k]}
                               for k in range(16))
        if len(pivots) != 6:
            return None
        edges.append(list(pivots.values()))
        top = rotate(top)
    return edges


def top_tests(top, field):
    for _ in I:
        if len(field.echelon(rows_of(top, 64))) != 4:
            return False
        nxt = rotate(top)
        # U_i times the last letter, and the first letter times U_(i+1).
        cols = []
        for a, b in product(I, repeat=2):
            cols.append({4*j+a: top[4*j+b] for j in range(64) if top[4*j+b]})
            cols.append({64*a+j: nxt[4*j+b] for j in range(64) if nxt[4*j+b]})
        if len(field.echelon(cols)) != 31:
            return False
        top = nxt
    return True


class AlgebraicPaths(Paths):
    """Re-use path enumeration. Reduce coefficients before each elimination."""

    def __init__(self, field, edges, cuts=None):
        super().__init__(edges, cuts)
        self.field = field

    def project(self, rows, size):
        def mod(row):
            return {j: x for j, y in row.items() if (x := y % self.field.q)}
        return self.field.quotient(map(mod, rows), size)

    def check(self, n, expected):
        for p in I:
            old = self.bases[p][n-1]
            free, images = self.project(self.equations(p, n), 4*len(old))
            if len(free) != expected:
                return False
            if self.quartics and n <= 12:
                # The previous layer injects into four copies of the next one.
                matrix = ({a*expected+j: x for a in I for j, x in images[4*k+a].items()}
                          for k in range(len(old)))
                if len(self.field.echelon(matrix)) != len(old):
                    return False
            self.bases[p].append([old[k//4]+(k % 4,) for k in free])
            self.steps[p].append(images)
        return True

    def center(self):
        def equations():
            for p, i in product(I, repeat=2):
                block = [{} for _ in self.bases[p][5]]
                q = (p+1) % 4
                for j, w in enumerate(self.bases[p][4]):
                    for k, x in self.image(p, w+(i,)).items():
                        block[k][35*p+j] = x
                for j, w in enumerate(self.bases[q][4]):
                    for k, x in self.image(p, (i,)+w).items():
                        block[k][35*q+j] = -x
                yield from block
        free, images = self.project(equations(), 140)
        if len(free) != 5:
            return None
        centers = [[{} for _ in I] for _ in free]
        for p in I:
            for k, w in enumerate(self.bases[p][4]):
                for j, x in images[35*p+k].items():
                    centers[j][p][w] = x
        return centers


def exact(top, field, edges):
    if not top_tests(top, field):
        return None
    paths = AlgebraicPaths(field, edges)
    if not all(paths.check(n, comb(n+3, 3)) for n in range(1, 6)):
        return None
    center = paths.center()
    if center is None:
        return None
    for direction in directions():
        cuts = [[] for _ in I]
        for p, j in product(I, repeat=2):
            row = center[j+1][p].copy()
            add(row, center[0][p], -direction[j])
            cuts[p].append(row)
        quotient = AlgebraicPaths(field, edges, cuts)
        if all(quotient.check(n, size) for n, size in enumerate(CUT[1:], 1)):
            return direction
    return None
