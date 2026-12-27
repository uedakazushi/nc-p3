"""Exact all-degree AS recognition and finite-edge component recognition over QQ.

Input is a JSON list of 256 integers or rational strings, in lexicographic
order of slots 0,1,2,3.  Geometry is tested over the algebraic closure.
Finite-edge output uses B for O_8 (elliptic octic cover) and W for Q_30
(30-nodal quartic), including special points on those components.
See sections/{finite_rank_recognition,positive_rank_recognition,edge_syzygy_ranks,
one_sided_cubic_test,maximal_minor_profile,unconditional_edge_finiteness,
finite_axis_forms,finite_axis_boundary,trisecant_growth,finite_cubic_automatic,
graph_cubic_automatic}.tex.
The one-prime shortcut certifies AS only by good reduction with checked
rational adjacent ranks. Failure always falls back to the rational test.
"""
import argparse
from itertools import combinations, combinations_with_replacement, permutations, product
import json
from math import comb
from pathlib import Path

import sympy as sp
from flint import fmpq, fmpq_mat, nmod_mat

from residue_center import certify_by_reduction, directions

I = range(4)
ONE = fmpq(1)


def add(row, other, scale):
    for i, x in other.items():
        z = row.get(i, 0) + scale*x
        if z:
            row[i] = z
        else:
            row.pop(i, None)


def reduction(rows, size):
    """Sparse echelon and quotient projections, keeping the nonpivot columns."""
    if 70 <= size <= 180:
        rows = list(rows)
        mat = fmpq_mat(len(rows), size)
        for i, row in enumerate(rows):
            for j, x in row.items():
                mat[i, j] = x
        reduced, rank = mat.rref()
        pivots = [next(j for j in range(size) if reduced[i, j]) for i in range(rank)]
        free = [k for k in range(size) if k not in pivots]
        images = {k: {j: ONE} for j, k in enumerate(free)}
        for i, k in enumerate(pivots):
            images[k] = {j: -reduced[i, h] for j, h in enumerate(free) if reduced[i, h]}
        return free, images
    piv = {}
    for row in rows:
        row = dict(row)
        while row:
            i = min(row)
            if i in piv:
                add(row, piv[i], -row[i])
            else:
                piv[i] = {k: v/row[i] for k, v in row.items()}
                break
    free = [i for i in range(size) if i not in piv]
    images = {k: {j: ONE} for j, k in enumerate(free)}
    for k in sorted(piv, reverse=True):
        row = {}
        for j, x in piv[k].items():
            if k != j:
                add(row, images[j], -x)
        images[k] = row
    return free, images


def sparse(row):
    return {i: fmpq(str(x)) for i, x in enumerate(row) if x}


def monomials(n):
    return list(combinations_with_replacement(I, n))


def edge_cokernel(rel, degree):
    """Cokernel of the one-sided multiplication map with degree-l coefficients."""
    words = monomials(degree)
    indices = {word: j for j, word in enumerate(monomials(degree+1))}
    mat = fmpq_mat(6*len(words), 4*len(indices))
    for j, word in enumerate(words):
        offsets = [4*indices[tuple(sorted(word+(i,)))] for i in I]
        for a, relation in enumerate(rel):
            for k, value in relation.items():
                mat[6*j+a, offsets[k//4]+k%4] = value
    return mat.ncols()-mat.rank()


def maximal_minors(rel):
    """Fifteen quartics in the first position, represented by sorted words."""
    matrix = [[[(k//4, value) for k, value in r.items() if k%4 == j]
               for j in I] for r in rel]
    minors = []
    for rows in combinations(range(6), 4):
        poly = {}
        for cols in permutations(I):
            sign = (-1)**sum(a > b for a, b in combinations(cols, 2))
            for term in product(*(matrix[i][j] for i, j in zip(rows, cols))):
                word = tuple(sorted(k for k, value in term))
                c = sign
                for k, value in term:
                    c *= value
                poly[word] = poly.get(word, 0)+c
        minors.append({w: c for w, c in poly.items() if c})
    return minors


def minor_cokernel(minors, n):
    """Degree n of the unsaturated quotient by the maximal minors."""
    words = monomials(n-4)
    indices = {word: j for j, word in enumerate(monomials(n))}
    mat = fmpq_mat(len(minors)*len(words), len(indices))
    for i, poly in enumerate(minors):
        for j, word in enumerate(words):
            for w, c in poly.items():
                mat[i*len(words)+j, indices[tuple(sorted(w+word))]] = c
    return mat.ncols()-mat.rank()


def graph_profile(rel):
    """Apply after the four forward point-fiber tests on a standard window."""
    minors = maximal_minors(rel)
    if minor_cokernel(minors, 6) == 20:
        return {"dimension": 0, "length": 20}
    x = sp.symbols("x:4")
    common = sp.Poly(0, *x, domain=sp.QQ)
    for poly in minors:
        terms = {tuple(w.count(j) for j in I): sp.Rational(str(c)) for w, c in poly.items()}
        common = common.gcd(sp.Poly.from_dict(terms, *x, domain=sp.QQ))
        if common.total_degree() == 0 and not common.is_zero:
            break
    if common.is_zero:
        return {"dimension": 3}
    if common.total_degree() > 0:
        return {"dimension": 2, "surface_degree": int(common.total_degree())}
    c8 = minor_cokernel(minors, 8)
    ranges = [(23, 23), (24, 27), (28, 32), (34, 36), (40, 41), (46, 46), (52, 52)]
    d = next(i for i, (lo, hi) in enumerate(ranges, 1) if lo <= c8 <= hi)
    g = c8-19-4*d
    return {"dimension": 1, "degree": d, "arithmetic_genus": g,
            "finite_defect": 18-4*d+2*g}


def _minor_test(rel, degree, reverse=False):
    if reverse:
        rel = [{4*(k % 4)+k//4: c for k, c in row.items()} for row in rel]
    return minor_cokernel(maximal_minors(rel), degree) == 20


def finite_edge_by_minors(rel):
    """Any six independent bilinear equations on P^3 x P^3, no graph hypothesis."""
    return _minor_test(rel, 4, reverse=True) and _minor_test(rel, 6)


def finite_window(edges):
    """For a tensor with both adjacent ranks six, opposite relation spaces suffice."""
    return (_minor_test(edges[2], 4) and _minor_test(edges[2], 4, reverse=True)
            and finite_edge_by_minors(edges[0]))


def finite_edge(rel):
    """Independent 121-point test, also valid without the point-fiber assumption."""
    target = dict(zip(product(monomials(4), monomials(3)), range(700)))
    indices = [[target[tuple(sorted(x+(i,))), tuple(sorted(y+(j,)))]
                for i, j in product(I, repeat=2)]
               for x, y in product(monomials(3), monomials(2))]
    # One nonzero minor at t=2 suffices. All other outcomes fall back to QQ.
    prime = 65521
    if all(int(x.denominator) % prime for r in rel for x in r.values()):
        mat = nmod_mat(1400, 700, prime)
        rules = [{k: int(x.numerator)*pow(int(x.denominator), -1, prime) % prime
                  for k, x in r.items()} for r in rel]
        rules.append({4*i+j: 2**(i+j) for i, j in product(I, repeat=2)})
        for a, r in enumerate(rules):
            for j, ix in enumerate(indices):
                for k, c in r.items():
                    mat[200*a+j, ix[k]] = c
        if mat.rank() == 700:
            return True
    basis, proj = reduction(({ix[k]: v for k, v in r.items()}
                             for r in rel for ix in indices), 700)
    if len(basis) != 20:  # finite CI, twisted Koszul with six equations
        return False
    for t in range(121):
        powers = [t**(i+j) for i, j in product(I, repeat=2)]
        def rows():
            for ix in indices:
                row = {}
                for u, c in zip(ix, powers):
                    if c:
                        add(row, proj[u], c)
                yield row
        if not reduction(rows(), len(basis))[0]:
            return True
    return False


def evaluation_cubics(rel, transpose=False):
    """Coefficient matrix of the eighty submaximal minors."""
    if len(rel) != 6:
        raise ValueError("Expected six rows")
    # Rows of the 6 by 4 evaluation matrix, as lists of linear forms.
    matrix = [[{(i,): r[k] for i in I
                if (k := (4*j+i if transpose else 4*i+j)) in r}
               for j in I] for r in rel]
    indices = {word: i for i, word in enumerate(monomials(3))}
    cubics = fmpq_mat(80, 20)
    for t, (rows, cols) in enumerate(product(combinations(range(6), 3), combinations(I, 3))):
        for a, b, c in permutations(cols):
            sign = (-1)**((a > b)+(a > c)+(b > c))
            linear = [matrix[i][j].items() for i, j in zip(rows, (a, b, c))]
            for (x, u), (y, v), (z, w) in product(*linear):
                ix = indices[tuple(sorted(x+y+z))]
                cubics[t, ix] += sign*u*v*w
    return cubics


def rank_three_everywhere(rel, transpose=False):
    """No projective rank drop below three, over the algebraic closure."""
    cubics = evaluation_cubics(rel, transpose)
    if len(reduction(rel, 16)[0]) == 10:
        return cubics.rank() == 20
    # External callers may give six dependent rows, outside the window hypothesis.
    return cubic_ideal_test(cubics)


def cubic_ideal_test(cubics):
    """Separate comparison: degree-nine ideal test for arbitrary cubic systems."""
    indices = {word: i for i, word in enumerate(monomials(3))}
    mat = cubics
    for degree in range(3, 10):
        basis, rank = mat.rref()
        if rank == len(indices):
            return True
        if degree == 9 or not rank:
            return False
        previous = indices
        indices = {word: i for i, word in enumerate(monomials(degree+1))}
        mat = fmpq_mat(4*rank, len(indices))
        for word, i in previous.items():
            for j in I:
                ix = indices[tuple(sorted(word+(j,)))]
                for k in range(rank):
                    mat[4*k+j, ix] = basis[k, i]


def point_fibers(edges):
    """Both projections, for a window already checked to be finite Frobenius."""
    return all(evaluation_cubics(r).rank() == 20 for r in edges)


def axis(w, position):
    rows = []
    for i, j in combinations(I, 2):
        for a, b in product(I, repeat=2):
            row = [0]*16
            for k in I:
                def value(h):
                    return w[4*h+a, 4*k+b] if position == 0 else w[4*a+h, 4*b+k]
                row[4*k+j], row[4*k+i] = value(i), -value(j)
            rows.append(row)
    ker = sp.Matrix(rows).nullspace()
    # On a finite Frobenius input the two edge conditions force uniqueness.
    if len(ker) == 1:
        g = ker[0].reshape(4, 4)
        if g.det():
            return g
    return None


def conic_system(q, relations, *, data=False):
    """Restriction of the rank-one equations to a smooth plane conic, twisted by 2."""
    h = sp.Matrix.hstack(*q.columnspace())
    rows = list(h.T.rref()[1])
    left = h[rows, :].inv()*sp.eye(4)[rows, :]
    form = left*q*left.T
    rows = sp.Matrix.vstack(*[(h.T*r).reshape(1, 12) for r in relations])
    ann = [v.reshape(3, 4) for v in rows.nullspace()]
    assert len(ann) == 6

    def words(n):
        return list(combinations_with_replacement(range(3), n))

    def quotient(n):
        # Canonical projection, modulo the principal quadric.
        w = words(n)
        eqs = sp.zeros(len(w), len(words(n-2)))
        for k, u in enumerate(words(n-2)):
            for i, j in product(range(3), repeat=2):
                eqs[w.index(tuple(sorted(u+(i, j)))), k] += form[i, j]
        return sp.Matrix.vstack(*(v.T for v in eqs.T.nullspace()))

    degree2, degree3 = quotient(2), quotient(3)
    piv = degree2.rref()[1]
    mon = [words(2)[j] for j in piv]
    mult = [degree3[:, [words(3).index(tuple(sorted(w+(i,)))) for w in mon]]
            for i in range(3)]
    mat = sp.Matrix.vstack(*(sum((sp.kronecker_product(a[i, :], mult[i])
                                  for i in range(3)), sp.zeros(7, 20)) for a in ann))
    assert mat.shape == (42, 20)
    return (mat, h, form, mon) if data else mat


def conic_test(q, relations):
    return conic_system(q, relations).to_DM().rank() < 20


def binary_frames(q, relations):
    """Return bases in U and Q for the compressed multiplication, or None."""
    mat, h, form, mon = conic_system(q, relations, data=True)
    kernel = mat.nullspace()
    if not kernel:
        return None
    if len(kernel) != 2:
        raise ValueError("Unexpected conic kernel. Check finite-edge assumptions.")
    variables = sp.symbols("x y z")
    x = sp.Matrix(variables)
    quad = (x.T*form*x)[0]
    basis = sp.Matrix([x[i]*x[j] for i, j in mon])
    y, z = [v.reshape(4, 5)*basis for v in kernel]
    k = next(i for i in I if y[i] != 0)
    s, t = y[k], z[k]

    def frame(v):
        # Values at [s:t] in the monomial basis are proportional to v on C.
        n = len(v)
        powers = [s**(n-1-j)*t**j for j in range(n)]
        rows = {}
        for i, j in combinations(range(n), 2):
            for k, p in enumerate(powers):
                for a, b, sign in ((i, j, 1), (j, i, -1)):
                    rem = sp.rem(sp.expand(v[b]*p), quad, *variables)
                    for w, c in sp.Poly(rem, *variables).terms():
                        rows.setdefault((i, j, w), [0]*(n*n))[a*n+k] = sign*c
        m, = sp.Matrix(list(rows.values())).nullspace()
        return m.reshape(n, n).inv().T

    return h*frame(x), frame(y)


def cone_test(q, relations):
    # Write the symmetric tensor as a sum of three rational squares with weights.
    parts = []
    while not q.is_zero_matrix:
        v = next(v for v in list(sp.eye(4).columnspace()) +
                 [sp.eye(4)[:, i]+sp.eye(4)[:, j] for i, j in combinations(I, 2)]
                 if (v.T*q*v)[0])
        p = q*v
        c = 1/(v.dot(p))
        parts.append((c, p))
        q = q-c*p*p.T
    (a, u), (b, v), (c, h) = parts
    # Restrict scalars in QQ[s,t]/(s^2+b/a,t^2+c/a).
    eye = sp.eye(4)
    s = sp.kronecker_product(sp.Matrix([[0, -b/a], [1, 0]]), sp.eye(2))
    t = sp.kronecker_product(sp.eye(2), sp.Matrix([[0, -c/a], [1, 0]]))
    matrix = sp.zeros(144, 64)
    for k, r in enumerate(relations):
        ur, vr, hr = [p.T*r for p in (u, v, h)]
        coeffs = [[ur[j]*eye+vr[j]*s, hr[j]*t, ur[j]*eye-vr[j]*s] for j in I]
        for i, j in product(range(2), range(3)):
            m = 4*(6*k+3*i+j)
            for col in I:
                n = 4*(4*j+col)
                matrix[m:m+4, n:n+4] = coeffs[col][i+1]
                matrix[m:m+4, n+16:n+20] = -coeffs[col][i]
    return matrix.to_DM().rank() < 64


def binary(cut, relations):
    """The symmetric cut has rows indexed by the first and third arguments."""
    pairs = list(combinations_with_replacement(I, 2))
    left = cut[[4*i+j for i, j in pairs], :].T.nullspace()
    if len(left) != 2:
        return False

    def quadric(row):
        q = sp.zeros(4)
        for (i, j), c in zip(pairs, row):
            q[i, j] = q[j, i] = c if i == j else c/2
        return q
    p, q = map(quadric, left)
    t = sp.Symbol("t")
    det = sp.Poly((p+t*q).det(), t, domain=sp.QQ)
    if det.is_zero:
        return False
    # In each orientation a bad cone is unique, hence rational by descent.
    cones = [p+x*q for x, n in det.ground_roots().items() if n >= 2]
    if det.degree() <= 2:
        cones.append(q)
    return any(a.rank() == 3 and conic_test(a, relations) for a in cones)


def bisymmetric_by_conics(w):
    perms = list(product(I, repeat=2))
    cut = sp.Matrix([[w[4*i+j, 4*k+l] for j, l in perms] for i, k in perms])
    rel = [c.reshape(4, 4) for c in w.columnspace()]
    if binary(cut, rel) or binary(cut.T, [r.T for r in rel]):
        return []
    _, matrix = alternating_system(w)
    return ["B", "W"] if matrix.rank() < 45 else ["B"]


def alternating_system(w):
    """Columns of w span R in U tensor V. Return K and the 60 by 45 system."""
    k = w.T.nullspace()
    rows = []
    for a, b in combinations(k, 2):
        f = a*b.T-b*a.T
        rows.append([f[4*i+j, 4*h+l]+f[4*h+j, 4*i+l]
                     for i, h in combinations_with_replacement(I, 2)
                     for j, l in combinations(I, 2)])
    return sp.Matrix.hstack(*k), sp.Matrix(rows).T.to_DM()


def axis_form(w):
    """Return the unique direction in ambient coordinates, or the zero form."""
    k, matrix = alternating_system(w)
    basis = matrix.to_field().nullspace()
    if not basis.shape[0]:
        return sp.zeros(16)
    if basis.shape[0] != 1:
        raise ValueError("Expected a finite window with this symmetry axis")
    form = sp.zeros(10)
    for (i, j), c in zip(combinations(range(10), 2), basis.to_Matrix()):
        form[i, j], form[j, i] = c, -c
    return k*form*k.T


def reflection_ranks(w):
    """Use the same edge twice, reversing its two factors for the second axis."""
    flip = [4*j+i for i, j in product(I, repeat=2)]
    return tuple(axis_form(edge).to_DM().rank() for edge in (w, w[flip, :]))


def bisymmetric(w):
    ranks = reflection_ranks(w)
    if 6 in ranks:
        return []
    return ["B", "W"] if ranks == (8, 8) else ["B"]


def axis_ranks(w, position):
    """Single axis at 0,2 or 1,3. Each form uses the axis as first slot."""
    if position == 1:
        flip = [4*j+i for i, j in product(I, repeat=2)]
        w = w[flip, flip]
    return tuple(axis_form(edge).to_DM().rank() for edge in (w, w.T))


class Paths:
    """Append one arrow at a time, inserting the last relation only."""
    def __init__(self, edges, quartics=None):
        self.edges = edges
        self.quartics = quartics
        self.bases = [[ [()] ] for _ in I]
        self.steps = [[None] for _ in I]

    def image(self, start, word, degree=0, index=0):
        row = {index: ONE}
        for j, i in enumerate(word, degree+1):
            nxt = {}
            for h, c in row.items():
                add(nxt, self.steps[start][j][4*h+i], c)
            row = nxt
        return row

    def equations(self, start, n):
        if n >= 2:
            for j in range(len(self.bases[start][n-2])):
                prev = self.steps[start][n-1]
                for rel in self.edges[(start+n-2) % 4]:
                    row = {}
                    for k, c in rel.items():
                        a, b = divmod(k, 4)
                        for h, v in prev[4*j+a].items():
                            key = 4*h+b
                            row[key] = row.get(key, 0)+c*v
                    yield {k: x for k, x in row.items() if x}
        if n >= 4 and self.quartics:
            for j in range(len(self.bases[start][n-4])):
                for rel in self.quartics[(start+n-4) % 4]:
                    row = {}
                    for word, c in rel.items():
                        prefix = self.image(start, word[:-1], n-4, j)
                        add(row, {4*h+word[-1]: v for h, v in prefix.items()}, c)
                    yield row

    def check(self, n, expected, *, upper_bound=False):
        for p in I:
            old = self.bases[p][n-1]
            free, images = reduction(self.equations(p, n), 4*len(old))
            if len(free) > expected or (not upper_bound and len(free) < expected):
                return False
            self.bases[p].append([old[k//4]+(k % 4,) for k in free])
            self.steps[p].append(images)
        return True

    def top_socle(self, top):
        """No nonzero right socle below top. Columns index a basis of degree n."""
        for start in I:
            for n in range(top):
                size = len(self.bases[start][n])
                rows = {}
                for j, image in self.steps[start][n+1].items():
                    for k, c in image.items():
                        rows.setdefault((j % 4, k), {})[j // 4] = c
                if reduction(rows.values(), size)[0]:
                    return False
        return True

    def center(self):
        unknowns = [(p, w) for p in I for w in self.bases[p][4]]
        rows = {}
        for j, (p, word) in enumerate(unknowns):
            for i in I:
                for q, path, sign in [(p, word+(i,), 1), ((p-1) % 4, (i,)+word, -1)]:
                    for h, c in self.image(q, path).items():
                        rows.setdefault((q, i, h), {})[j] = sign*c
        free, images = reduction(rows.values(), len(unknowns))
        if len(free) != 5:
            return None
        centers = [[{} for _ in I] for _ in free]
        for k, (p, word) in enumerate(unknowns):
            for j, c in images[k].items():
                centers[j][p][word] = c
        return centers


def solve_block_system(system, unknowns, step):
    """Eliminate each connected block, carrying all lower terms at once."""
    adjacent = {k: [] for k in unknowns}
    for i, (row, rem) in enumerate(system):
        if not row and rem:
            return False
        for k in row:
            adjacent[k].append(i)
    while adjacent:
        keys = [next(iter(adjacent))]
        indices = set()
        for k in keys:
            if k not in adjacent:
                continue
            for j in adjacent.pop(k):
                if j not in indices:
                    indices.add(j)
                    keys.extend(system[j][0])
        keys = sorted(set(keys))
        offsets = {k: i for i, k in enumerate(keys)}
        rhs = sorted(set().union(*(system[j][1].keys() for j in indices)))
        positions = {k: i+len(keys) for i, k in enumerate(rhs)}
        mat = fmpq_mat(len(indices), len(keys)+len(rhs))
        for i, j in enumerate(sorted(indices)):
            row, rem = system[j]
            for k, x in row.items():
                mat[i, offsets[k]] = x
            for k, x in rem.items():
                mat[i, positions[k]] = -x
        reduced, rank = mat.rref()
        if rank != len(keys):
            return False
        for i, k in enumerate(keys):
            if reduced[i, i] != 1:
                return False
            step[k] = {h: reduced[i, j] for h, j in positions.items() if reduced[i, j]}
    return True


def free_lift(start, edges, equations, bases):
    """Central degree-four variables on the left, basis words on the right."""
    words = bases[start]+[[]]
    step = {}

    def act(w, tail):
        row = {((), w): ONE}
        for letter in tail:
            out = {}
            for (z, u), c in row.items():
                for (a, v), b in step[u, letter].items():
                    k = (tuple(sorted(z+a)), v)
                    out[k] = out.get(k, 0)+c*b
            row = {k: x for k, x in out.items() if x}
        return row

    for n in range(1, 15):
        # rel = variable for quartics, zero for quadrics. The last arrow
        # on words of degree n-1 is unknown. All lower steps are P-linear.
        system = []
        unknowns = []
        for w, i in product(words[n-1], I):
            if w+(i,) in words[n]:
                step[w, i] = {((), w+(i,)): ONE}
            else:
                unknowns.append((w, i))
        for d in (2, 4):
            if n < d:
                continue
            rels = edges[(start+n-2) % 4] if d == 2 else equations[(start+n-4) % 4]
            for u in words[n-d]:
                for j, rel in enumerate(rels):
                    row = {}
                    rem = {} if d == 2 else {((j,), u): -ONE}
                    for k, scalar in rel.items():
                        tail = divmod(k, 4) if d == 2 else k
                        for (z, w), c in act(u, tail[:-1]).items():
                            key = (w, tail[-1])
                            if key not in step:
                                assert not z
                                row[key] = row.get(key, 0)+c*scalar
                            else:
                                for (a, v), b in step[key].items():
                                    term = (tuple(sorted(a+z)), v)
                                    rem[term] = rem.get(term, 0)+b*c*scalar
                    row = {k: x for k, x in row.items() if x}
                    rem = {k: x for k, x in rem.items() if x}
                    system.append((row, rem))
        if not solve_block_system(system, unknowns, step):
            return False
    return True


def five_center_bound(edges, centers, expected):
    """Any successful four-center cut surjects onto the full cut."""
    full = Paths(edges, [[z[p] for z in centers] for p in I])
    return all(full.check(n, expected[n], upper_bound=True) for n in range(1, 9))


def walsh(edges, *, compare_lifts=False):
    paths = Paths(edges)
    if not all(paths.check(n, comb(n+3, 3)) for n in range(1, 6)):
        return []
    centers = paths.center()
    if centers is None:
        return []
    expected = [sum(sum(w) == i for w in product(I, repeat=4)) for i in range(13)]
    for index, a in enumerate(directions()):
        equations = [[] for _ in I]
        for p, j in product(I, repeat=2):
            row = centers[j+1][p].copy()
            add(row, centers[0][p], -a[j])
            equations[p].append(row)
        quotient = Paths(edges, equations)
        # A successful truncated socle test forces vanishing in degree 13.
        # A failed test need not give a finite cut. Keep trying directions.
        if not (all(quotient.check(n, expected[n]) for n in range(1, 13))
                and quotient.top_socle(12)):
            # An excess for the full center rules out every remaining direction.
            if index == 0 and not five_center_bound(edges, centers, expected):
                return []
            continue
        if compare_lifts:
            assert five_center_bound(edges, centers, expected)
            assert quotient.check(13, 0)
            assert all(free_lift(p, edges, equations, quotient.bases) for p in I)
        return ["W"]
    return []


def overlap_dimension(edges, i):
    """Kernel dimension of the 64 by 48 sum of adjacent inclusions over QQ."""
    matrix = fmpq_mat(64, 48)
    for j, rel in enumerate(edges[i]):
        for k, value in rel.items():
            for u in I:
                matrix[4*k+u, 4*j+u] = value
    for j, rel in enumerate(edges[(i+1) % 4]):
        for k, value in rel.items():
            for u in I:
                matrix[16*u+k, 24+6*u+j] = value
    return 48-matrix.rank()


def direct_intersections(edges):
    """Reference test, also used when fibers fail and outside-X is needed."""
    for i in I:
        for n, expected in [(3, 4), (4, 1)]:
            spaces = [sp.Matrix(6, 16, lambda a, b: edges[(i+j) % 4][a].get(b, 0)).nullspace()
                      for j in range(n-1)]
            rows = sp.Matrix.vstack(*(sp.kronecker_product(
                sp.eye(4**j), sp.Matrix.hstack(*s).T, sp.eye(4**(n-2-j)))
                for j, s in enumerate(spaces)))
            if 4**n-rows.to_DM().rank() != expected:
                return False
    return True


def recognize(w, as_only=False, profile=False, *, compare_lifts=False):
    if w.shape != (16, 16) or any(x.is_Rational is not True for x in w):
        raise ValueError("Expected a rational 16 by 16 flattening")
    edges = []
    for _ in I:
        cols = w.columnspace()
        if len(cols) != 6:
            return "outside-X"
        edges.append([sparse(c) for c in cols])
        entries = list(w)
        w = sp.Matrix(16, 16, [entries[64*(i % 4)+i//4] for i in range(256)])
    finite = finite_window(edges)
    graph = finite or point_fibers(edges)
    if graph:
        # In positive dimension the graph criterion already implies AS
        # and recovers all cubic and quartic intersections.
        if finite and overlap_dimension(edges, 0) != 4:
            return "outside-X"
    else:
        # Graph failure excludes AS. Keep the distinction between non-AS
        # Frobenius windows and inputs outside the window parameter space.
        tensor = w
        for _ in I:
            if tensor.reshape(4, 64).rank() != 4:
                return "outside-X"
            tensor = sp.Matrix(16, 16, [tensor[64*(i % 4)+i//4] for i in range(256)])
        if not direct_intersections(edges):
            return "outside-X"
    if profile:
        return graph_profile(edges[0]) if graph else "failed-point-fibers"
    if not finite:
        return graph if as_only else "positive-dimensional"
    g, h = axis(w, 0), axis(w, 1)
    if g is not None and h is not None:
        memberships = bisymmetric(w)
    elif g is not None or h is not None:
        memberships = ["W"] if axis_ranks(w, int(g is None)) == (10, 10) else []
    elif not compare_lifts and certify_by_reduction(w) is not None:
        # Both axes have been excluded over QQ. A certified AS point with
        # four finite edges in this branch belongs only to Q_30.
        memberships = ["W"]
    else:
        memberships = walsh(edges, compare_lifts=compare_lifts)
    return bool(memberships) if as_only else memberships


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--graph-profile", action="store_true",
                      help="report graph dimension and numerical invariants after point-fiber checks")
    mode.add_argument("--as-only", action="store_true",
                        help="return true/false on all of X, or outside-X")
    args = parser.parse_args()
    data = json.loads(args.file.read_text())
    if not isinstance(data, list) or len(data) != 256 or not all(type(x) in (int, str) for x in data):
        parser.error("Expected 256 integer or rational string entries")
    print(json.dumps(recognize(sp.Matrix(16, 16, [sp.Rational(x) for x in data]), as_only=args.as_only,
                               profile=args.graph_profile)))
