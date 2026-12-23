"""One-prime certificate of all-degree AS regularity of a rational four-window.

See prop:residue-center-certificate in sections/finite_rank_recognition.tex.
A failed test is inconclusive. Never infer an upper rank bound in characteristic
zero from the reduction. All returned directions refer to the indicated prime
and to the reduced row-echelon bases, not to characteristic-zero central lifts.
"""
from itertools import product
from math import comb, gcd, lcm

from flint import fmpz_mat, nmod_mat
import sympy as sp

try:
    import numpy as np
except ModuleNotFoundError:  # The rational test is also usable without numpy.
    np = None


I = range(4)
CUT = (1, 4, 10, 20, 31, 40, 44, 40, 31, 20, 10, 4, 1, 0)


def primitive(v):
    """Primitive integral representative of a nonzero rational tensor."""
    den = lcm(*(int(x.q) for x in v))
    w = [int(x*den) for x in v]
    first = next((a for a in w if a), 0)
    if not first:
        raise ValueError('Zero projective point')
    scale = gcd(*w) * (1 if first > 0 else -1)
    return tuple(a//scale for a in w)


def directions():
    """Unisolvent simplex in x4=0 in characteristic zero."""
    for d in range(5):
        for a in product(range(d+1), repeat=3):
            if sum(a) == d:
                yield (*a, 0)


def certify_by_reduction(w, prime=65521):
    """Return a successful four-center direction or None, never a rejection.

    The input is a rational 16 by 16 SymPy flattening. The bound on prime
    keeps every int64 product sum exact. At most 64 terms of absolute value
    below 2**32 enter a sum between reductions (prefix path dimensions <=56).
    """
    if type(prime) is not int or not 2 <= prime <= 65521 or not sp.isprime(prime):
        raise ValueError('Expected a prime between 2 and 65521')
    if w.shape != (16, 16) or any(x.is_Rational is not True for x in w):
        raise ValueError('Expected a rational 16 by 16 flattening')
    if np is None or not any(w):
        return None
    values = primitive(w)
    # The other two cuts are transposes. These are *integer* ranks.
    shifted = [values[64*(i % 4)+i//4] for i in range(256)]
    if any(fmpz_mat(16, 16, v).rank() != 6 for v in (values, shifted)):
        return None
    tensor = np.array([v % prime for v in values], dtype=np.int64).reshape((4,)*4)
    field = _Residue(prime)
    edges = field.edges(tensor)
    if edges is None:
        return None
    center = field.center(edges)
    if center is None:
        return None
    for a in directions():
        if field.cut(edges, center, a):
            return a
    return None


class _Residue:
    def __init__(self, prime):
        self.p = prime

    def matrix(self, rows):
        return nmod_mat(rows.tolist(), self.p)

    def projection(self, rows, expected):
        """Return images of the coordinate rows and the free word indices.

        The same matrix has columns forming a basis for the right kernel.
        """
        reduced, rank = self.matrix(rows).rref()
        size = rows.shape[1]
        if size-rank != expected:
            return None, None
        echelon = np.array(reduced.tolist(), dtype=np.int64)[:rank]
        pivots = (echelon != 0).argmax(axis=1)
        free = np.setdiff1d(np.arange(size), pivots)
        images = np.zeros((size, expected), dtype=np.int64)
        images[free] = np.eye(expected, dtype=np.int64)
        images[pivots] = (-echelon[:, free]) % self.p
        return images, free

    def prefix(self, steps, start, end):
        """Images of a basis followed by all words on arrows start through end."""
        images = steps[start]
        for j in range(start+1, end+1):
            u, v, width = images.shape
            images = (images.reshape(-1, width) @ steps[j].reshape(width, -1))
            images = images.reshape(u, 4*v, -1) % self.p
        return images

    def edges(self, tensor):
        """One-letter and adjacent ranks, and the degree-four intersection."""
        rotations = [tensor.transpose(tuple((a+i) % 4 for a in I)) for i in I]
        edges = []
        identity = np.eye(4, dtype=np.int64)
        for i, t in enumerate(rotations):
            if self.matrix(t.reshape(4, 64)).rank() != 4:
                return None
            reduced, rank = self.matrix(t.reshape(16, 16).T).rref()
            if rank != 6:
                return None
            edges.append(np.array(reduced.tolist()[:6], dtype=np.int64).reshape(6, 4, 4))
            left = np.kron(t.reshape(64, 4), identity)
            right = np.kron(identity, rotations[(i+1) % 4].reshape(64, 4))
            if self.matrix(np.hstack((left, right))).rank() != 31:
                return None
        return edges

    def step(self, i, n, steps, edges, cuts, size):
        """Append the last arrow. Only relations ending there are new."""
        if n == 1:
            return np.eye(4, dtype=np.int64).reshape(1, 4, 4), np.arange(4)
        previous = steps[n-1]
        width = previous.shape[2]

        def insert(relations, prefix):
            # Rows (relation, starting basis), columns (previous basis, last letter).
            return np.einsum('xab,kaj->xkjb', relations, prefix).reshape(-1, 4*width)

        blocks = [insert(edges[(i+n-2) % 4], previous)]
        if n >= 4 and cuts is not None:
            blocks.append(insert(cuts[(i+n-4) % 4], self.prefix(steps, n-3, n-1)))
        images, free = self.projection(np.vstack(blocks) % self.p, size)
        if images is None:
            return None, None
        if cuts is not None and n <= 12:
            # Joint right-arrow kernel in degree n-1 must vanish.
            if self.matrix(images.reshape(width, 4*size)).rank() != width:
                return None, None
        return images.reshape(width, 4, size), free

    def center(self, edges):
        """Solve the degree-five commutators, with words in lexicographic order."""
        rows = np.zeros((4, 4, 56, 4, 35), dtype=np.int64)
        bases, full = [], []
        for i in I:
            steps = [None]
            basis = np.array([0])
            for n in range(1, 6):
                images, free = self.step(i, n, steps, edges, None, comb(n+3, 3))
                if images is None:
                    return None
                steps.append(images)
                if n < 5:
                    basis = 4*basis[free//4]+free % 4
            bases.append(basis)
            full.append(self.prefix(steps, 1, 5)[0])
        for i in I:
            k = (i+1) % 4
            for j in I:
                rows[i, j, :, i, :] = full[i][4*bases[i]+j].T
                rows[i, j, :, k, :] = -full[i][256*j+bases[k]].T
        kernel, _ = self.projection(rows.reshape(-1, 140) % self.p, 5)
        if kernel is None:
            return None
        center = np.zeros((4, 5, 256), dtype=np.int64)
        for i in I:
            center[i][:, bases[i]] = kernel[35*i:35*(i+1)].T
        return center

    def cut(self, edges, center, direction):
        a = np.array(direction, dtype=np.int64)
        cuts = (center[:, 1:]-center[:, :1]*a[None, :, None]) % self.p
        cuts = cuts.reshape(4, 4, 64, 4)
        for i in I:
            steps = [None]
            for n, size in enumerate(CUT[1:], 1):
                images, _ = self.step(i, n, steps, edges, cuts, size)
                if images is None:
                    return False
                steps.append(images)
        return True
