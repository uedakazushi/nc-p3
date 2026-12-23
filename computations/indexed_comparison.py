"""Geometric indexed isomorphism and minimal period for rational four-windows.

The CLI takes one or two flat JSON tensors in finite_rank_recognition format.
After all-degree AS recognition it decides over the algebraic closure of QQ.
Linear intertwiners are a necessary test.  The ordered-edge equations are
decisive, including when the quartic invariant vanishes or symmetries remain.
See sections/universal_edge_extension.tex and research/guides/indexed-comparison.md.
"""
import argparse
from functools import cached_property, lru_cache
from itertools import combinations, permutations, product
import json
from math import gcd
from pathlib import Path

from flint import fmpq, fmpz_mat, nmod_mat
import sympy as sp

from finite_rank_recognition import recognize
from residue_center import primitive


I = range(4)
PAIRS = tuple(product(I, repeat=2))


def rotate(v, i):
    """Lexicographic coefficient list starting at slot i."""
    size = 4**(i % 4)
    return tuple(v[a + (256//size)*b] for a in range(256//size) for b in range(size))


def orbit_dimension(tensor):
    """Projective dimension for the four-frame action on an integral tensor."""
    rows = []
    for i in I:
        w = rotate(tensor, i)
        for a, b in PAIRS:
            direction = [0]*256
            direction[64*a:64*(a+1)] = w[64*b:64*(b+1)]
            rows.append(rotate(direction, -i))
    return fmpz_mat(rows).rank()-1


def _alternating(stride, ordered=False):
    for q in permutations(I):
        if ordered and not q[1] < q[2] < q[3]:
            continue
        sign = (-1)**sum(q[i] > q[j] for i, j in combinations(I, 2))
        yield (*[stride*j for j in q], sign)


def polar(w):
    """Triple contraction with four volume forms, divided by 3!."""
    d = [0]*256
    # The last three letters of the first permutation can be sorted:
    # simultaneous permutation of the three copies preserves the sign.
    for a, b, c, e in product(_alternating(64, True), _alternating(16),
                              _alternating(4), _alternating(1)):
        coeff = a[4]*b[4]*c[4]*e[4]
        for j in (1, 2, 3):
            coeff *= w[a[j]+b[j]+c[j]+e[j]]
            if not coeff:
                break
        d[a[0]+b[0]+c[0]+e[0]] += coeff
    return tuple(d)


def _partial(m):
    return fmpz_mat(4, 4, [sum(m[4*i+k, 4*j+k] for k in I) for i, j in PAIRS])


def _trace(m):
    return sum(m[i, i] for i in I)


def _kernel(rows):
    """Small integral linear system, kernel columns over QQ."""
    k, dim = fmpz_mat(rows).nullspace()
    vectors = []
    for j in range(dim):
        v = [int(k[i, j]) for i in range(k.nrows())]
        common = gcd(*v)
        vectors.append([a//common for a in v])
    return sp.Matrix(vectors).T if dim else sp.zeros(k.nrows(), 0)


def _intertwiners(left, right):
    """Columns are row-major vectorizations of g with g L = R g."""
    if not left:
        return sp.eye(16)
    rows = []
    for (l, dl), (r, dr) in zip(left, right):
        for a, b in PAIRS:
            row = [int(dr*l[d, b] if a == c else 0) -
                   int(dl*r[a, c] if b == d else 0) for c, d in PAIRS]
            common = gcd(*row)
            if common:
                rows.append([v//common for v in row])
    return _kernel(rows) if rows else sp.eye(16)


def _word_basis(generators):
    """Greedy shortlex basis; entries are pairs (numerator, denominator)."""
    words = [(fmpz_mat(4, 4, [int(a == b) for a, b in PAIRS]), 1)]
    prime = 65521
    # The queue grows only when the selected word is independent. Extensions
    # of a skipped word are combinations of earlier words of at most that length.
    for mat, den in words:
        for x, d in generators:
            new = mat*x
            rows = [a.entries() for a, _ in words]+[new.entries()]
            mod = nmod_mat([[int(v % prime) for v in row] for row in rows], prime)
            if mod.rank() < len(rows) and fmpz_mat(rows).rank() < len(rows):
                continue
            words.append((new, den*d))
            if len(words) == 16:
                return words
    return None


def _trace_entries(rows, left_den, right_den, scale=1):
    """Normalize a 16x16 pairing, in row-major order."""
    return tuple(fmpq(v, left_den[j//16]*right_den[j % 16]*scale)
                 for j, v in enumerate(rows.entries()))


class ASWindow:
    """A standard projective four-tensor after the AS test."""

    def __init__(self, w):
        w = sp.Matrix(w)
        if recognize(w, as_only=True) is not True:
            raise ValueError('Input is not a standard AS four-window')
        self.tensor = primitive(w)

    @cached_property
    def dual(self):
        return polar(self.tensor)

    @cached_property
    def quartic(self):
        return sum(a*b for a, b in zip(self.tensor, self.dual))

    @lru_cache(maxsize=8)
    def matrices(self, i):
        """Return pairs (integer matrix, denominator), or no restrictions."""
        if not self.quartic:
            return ()
        w = fmpz_mat(16, 16, rotate(self.tensor, i))
        d = fmpz_mat(16, 16, rotate(self.dual, i))
        m = w*d.transpose()
        power = m
        out = []
        for exponent in (2, 3, 4):
            power = power*m
            out.append((_partial(power), self.quartic**exponent))
        return tuple(out)

    @lru_cache(maxsize=8)
    def signature(self, i):
        result = []
        for a, den in self.matrices(i):
            result.extend((sp.Rational(int(_trace(a)), den),
                           sp.Rational(int(_trace(a*a)), den**2)))
        return tuple(result)

    @lru_cache(maxsize=8)
    def edge(self, i):
        # Each column space has dimension six, independently of opposite rank.
        coeffs = rotate(self.tensor, i)
        reduced, _, rank = fmpz_mat(16, 16, coeffs).rref()
        pivots = [next(j for j in range(16) if reduced[r, j]) for r in range(rank)]
        return sp.ImmutableMatrix(16, 16, coeffs)[:, pivots]

    def trace_tables(self):
        """Complete invariant on the two-generator, rank-six open locus.

        Return four cyclic records (G, T2, T3, U) of flattened 16x16 trace
        pairings over QQ. G,T2,T3 belong to this slot, U to the edge starting
        here. None means the hypotheses fail. Compare with isomorphic() for
        a decision even in that case. No elimination or floating point.
        """
        if not self.quartic:
            return None
        bases = []
        for i in I:
            words = _word_basis(self.matrices(i)[:2])
            if words is None:
                return None
            dual = fmpz_mat([a.transpose().entries() for a, _ in words])
            bases.append((words, dual, [d for _, d in words]))

        records = []
        for i in I:
            w = fmpz_mat(16, 16, rotate(self.tensor, i))
            d = fmpz_mat(16, 16, rotate(self.dual, i))
            m = w*d.transpose()
            if m.rank() != 6:
                return None
            # Regroup the two row and two column indices by tensor factor.
            mixed = fmpz_mat(16, 16, [m[4*a+b, 4*c+e] for a, c in PAIRS for b, e in PAIRS])
            words, a, da = bases[i]
            _, b, db = bases[(i+1) % 4]
            gram = a*fmpz_mat([r.entries() for r, _ in words]).transpose()
            tables = [_trace_entries(gram, da, da)]
            for gen, den in self.matrices(i)[:2]:
                nxt = a*fmpz_mat([(r*gen).entries() for r, _ in words]).transpose()
                tables.append(_trace_entries(nxt, da, da, den))
            tables.append(_trace_entries(a*mixed*b.transpose(), da, db, self.quartic))
            records.append(tuple(tables))
        return tuple(records)

    @cached_property
    def orbit_dimension(self):
        return orbit_dimension(self.tensor)

    def _compatible(self, target, shift):
        if not isinstance(target, ASWindow):
            raise TypeError('Expected an ASWindow')
        return (bool(self.quartic) == bool(target.quartic)
                and all(self.signature(i) == target.signature((i+shift) % 4) for i in I)
                and (self is target or self.orbit_dimension == target.orbit_dimension))

    def edge_equations(self, target, shift=0, start=0):
        """Return L, R, (F_j) for *all* projective isomorphisms on one edge.

        None certifies emptiness. Otherwise use nonzero projective columns x,y
        with x.T*F_j*y = 0, and require (L*x).reshape(4,4) invertible.
        The edge maps are the row-major reshapes of L*x and R*y. Equations
        may still have no solutions. For the graded fibre use self as target,
        start=0 and shifts 0 and 1 for the acting group and the shift space.
        """
        if not self._compatible(target, shift):
            return None
        i = start % 4
        j = (i+shift) % 4
        left = _intertwiners(self.matrices(i), target.matrices(j))
        right = _intertwiners(self.matrices((i+1) % 4), target.matrices((j+1) % 4))
        if not left.cols or not right.cols:
            return None
        return left, right, _edge_forms(self.edge(i), target.edge(j), left, right)

    @lru_cache(maxsize=16)
    def _identity_slot(self, target, shift):
        """Positive certificate only. One frame can already be in place."""
        return any(_identity_edge(self.edge(i), target.edge((i+shift) % 4)) for i in I)

    def isomorphic(self, target, shift=0):
        """Compare self to the target shifted by shift, with indices fixed."""
        if not isinstance(target, ASWindow):
            raise TypeError('Expected an ASWindow')
        shift %= 4
        target_tensor = rotate(target.tensor, shift)
        if self.tensor in (target_tensor, tuple(-t for t in target_tensor)):
            return True
        if not self._compatible(target, shift):
            return False
        if self._identity_slot(target, shift):
            return True
        candidates = []
        for i in I:
            j = (i+shift) % 4
            space = _intertwiners(self.matrices(i), target.matrices(j))
            if space.cols == 0:
                return False
            if space.cols == 1:
                # No need to compute restrictions in the next slot.
                return _edge_test(self.edge(i), target.edge(j), space, sp.eye(16))
            candidates.append(space)
        i = min(I, key=lambda a: candidates[a].cols*candidates[(a+1) % 4].cols)
        return _edge_test(self.edge(i), target.edge((i+shift) % 4),
                          candidates[i], candidates[(i+1) % 4])

    def minimum_period(self):
        """Orbit size of the class under cyclic rotation."""
        # In a recovered window only the supplied edge may retain the
        # identification of an ordinary presentation.
        if self._identity_slot(self, 1):
            return 1
        if not self.isomorphic(self, 2):
            return 4
        return 1 if self.isomorphic(self, 1) else 2


def _identity_edge(source, target):
    """Only on AS inputs. With the first frame fixed, the kernel is zero
    or a line of invertible maps up to scale (cor:universal-edge-fibers).
    """
    perp = _kernel([[int(a) for a in row] for row in target.T.tolist()])
    tests = [perp[:, j].reshape(4, 4).T for j in range(perp.cols)]
    relations = [source[:, i].reshape(4, 4) for i in range(source.cols)]
    system = [[int(x) for x in q*r] for q, r in product(tests, relations)]
    return fmpz_mat(system).rank() < 16


def _edge_forms(source, target, left, right):
    """The sixty forms x^t L y for the two restricted matrix spaces."""
    relations = [source[:, i].reshape(4, 4) for i in range(source.cols)]
    perp = _kernel([[int(a) for a in row] for row in target.T.tolist()])
    tests = [perp[:, j].reshape(4, 4) for j in range(perp.cols)]
    return [left.T*sp.kronecker_product(q, r)*right
            for q, r in product(tests, relations)]


def _edge_test(source, target, left, right):
    """Test the two positions jointly.  Both arguments must be AS edges."""
    if not left.cols or not right.cols:
        return False
    if left.cols == 1 and not left.reshape(4, 4).det():
        return False
    if right.cols == 1 and not right.reshape(4, 4).det():
        return False
    forms = _edge_forms(source, target, left, right)
    if right.cols < left.cols:
        left, right = right, left
        forms = [m.T for m in forms]

    def accepts(g):
        if not (left*g).reshape(4, 4).det():
            return False
        matrix = sp.Matrix.vstack(*(g.T*m for m in forms))
        # For invertible g every nonzero solution in the other slot is
        # invertible by the one-sided lemma, even over an extension.
        return fmpz_mat(matrix.rows, matrix.cols, [int(a) for a in matrix]).rank() < right.cols

    if left.cols == 1:
        return accepts(sp.ones(1, 1))
    # These are only positive shortcuts.  Failure always goes to elimination.
    if left == sp.eye(16) and accepts(sp.eye(4).reshape(16, 1)):
        return True
    if accepts(sp.ones(left.cols, 1)):
        return True
    return _geometric_test(forms, left, right)


def _geometric_test(forms, left, right):
    """Nullstellensatz over QQ. No assumption on the dimension of the orbits."""
    x = sp.symbols(f'x0:{left.cols}')
    y = sp.symbols(f'y0:{right.cols}')
    u = sp.Symbol('u')
    g = (left*sp.Matrix(x)).reshape(4, 4)
    determinant = g.det(method='domain-ge')
    if not determinant:
        return False
    xy = sp.Matrix([a*b for a, b in product(x, y)])
    # A linear basis removes duplicate equations before the affine charts.
    reduced, _, rank = fmpz_mat([[int(x) for x in m] for m in forms]).rref()
    if rank == len(xy):
        return False
    basis = sp.Matrix([[int(reduced[i, j]) for j in range(len(xy))] for i in range(rank)])
    equations = list(basis*xy) if rank else []
    # h is invertible at any solution with g invertible and y nonzero.
    # One of the four entries of its first column can be normalized to 1.
    for i in I:
        row = right[4*i, :]
        pivot = next((j for j, a in enumerate(row) if a), None)
        if pivot is None:
            continue
        value = (1-sum(a*b for j, (a, b) in enumerate(zip(row, y)) if j != pivot))/row[pivot]
        chart = [v.xreplace({y[pivot]: value}) for v in equations]
        variables = (u, *x, *y[:pivot], *y[pivot+1:])
        gb = sp.groebner(chart+[u*determinant-1], *variables, domain=sp.QQ, order='grevlex')
        if not gb.contains(sp.Integer(1)):
            return True
    return False


def load_window(path):
    entries = json.loads(path.read_text())
    if not isinstance(entries, list) or len(entries) != 256 or not all(
            type(a) in (int, str) for a in entries):
        raise ValueError('Expected 256 integers or rational strings')
    return ASWindow(sp.Matrix(16, 16, [sp.Rational(a) for a in entries]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path)
    parser.add_argument('target', type=Path, nargs='?')
    parser.add_argument('--trace-tables', action='store_true',
                        help='emit exact tables for a single window, null outside the open locus')
    args = parser.parse_args()
    if args.trace_tables and args.target is not None:
        parser.error('--trace-tables takes one window')
    try:
        source = load_window(args.source)
        if args.trace_tables:
            tables = source.trace_tables()
            result = {'trace_tables': None if tables is None else
                      [[[str(x) for x in table] for table in slot] for slot in tables]}
        elif args.target is None:
            result = {'minimum_period': source.minimum_period()}
        else:
            result = {'indexed_isomorphic': source.isomorphic(load_window(args.target))}
    except (ValueError, TypeError, OSError, ZeroDivisionError) as exc:
        parser.error(str(exc))
    print(json.dumps(result))


if __name__ == '__main__':
    main()
