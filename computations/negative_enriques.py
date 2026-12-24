"""Genus-two members of Enriques pencils and the anti-invariant lattice.

Exact identities and finite checks for the negative Enriques sections.
No choice of a sample complex period is used to infer a Picard rank.
"""

from collections import Counter
from itertools import combinations, product

import sympy as sp

from negative_prym import decompositions


def pencil():
    a, u, t, q, lam = sp.symbols('a u t q lam')

    def g(x, y):
        return (x*x-1)*(x*x-q)*(y*y-1)*(y*y-lam)

    x = u**2
    assert sp.cancel(a**4*x*g(u, u/a) -
                     x*(x-1)*(x-q)*(x-a*a)*(x-lam*a*a)) == 0
    assert sp.cancel(g(u, sp.sqrt(lam)/t) - lam*g(u, t)/t**4) == 0
    assert sp.expand(g(-u, -t)-g(u, t)) == 0
    nodal = []
    for q, lam in [(2, 3), (2, 2), (-1, -1)]:
        roots = Counter(i/j for i, j in product(map(sp.Integer, (1, q)),
                                                map(sp.Integer, (1, lam))))
        assert all(r in (1, 2) for r in roots.values())
        n = Counter(roots.values())
        # Two choices of a. A bridge contributes two nodes.
        nodal.append((2*n[1], 2*n[2]))
        assert -4 + 2 + sum(4*r for r in roots.values()) == 12+2
    return nodal


def marks(n):
    """Group the ordered attachments by the Enriques member before quotient."""
    bits = Counter()
    injective = set()
    for a, b, j, k in decompositions(n):
        extra = frozenset((a, b))
        if n == 0:
            i, p, r = extra, j, k
        elif n == 1:
            i, p = (j, k) if a not in j else (k, j)
            r = extra
        else:
            i = (j | k) - extra
            p = r = extra
        assert len(i) == len(p) == len(r) == 2
        assert not i & (p | r) and len(p & r) == n
        key = i, frozenset((p, r))
        bits[key] += 1
        if n == 0:
            decoration = j
        elif n == 1:
            decoration = extra, a in j
        elif j == extra or k == extra:
            decoration = 'same', j == extra
        else:
            decoration = ('split', j if a in j else k, a in j)
        assert (key, decoration) not in injective
        injective.add((key, decoration))
    return Counter(bits.values())


def span(rows):
    codes = {0}
    for row in rows:
        codes |= {row ^ x for x in codes}
    return codes


def parity_code():
    """Graph of the six polar coefficients and 16 exceptional parities."""
    coords = range(4)
    rows = []
    for pos, (i, j) in enumerate(combinations(coords, 2)):
        for a, b in product(range(2), repeat=2):
            plane = sum(1 << v for v in range(16)
                        if (v >> i) & 1 == a and (v >> j) & 1 == b)
            rows.append((1 << (16+pos)) | plane)
    codes = span(rows)
    assert len(codes) == 2**11
    for word in codes:
        f = word & 65535
        # Direct equality on each unordered pair of elements of the group.
        t = word >> 16
        pairs = [(i, j) for p, (i, j) in enumerate(combinations(coords, 2))
                 if (t >> p) & 1]
        for x, y in combinations(range(16), 2):
            polar = (f ^ (f >> x) ^ (f >> y) ^ (f >> (x ^ y))) & 1
            assert polar == sum(((x >> i) & (y >> j) & 1)
                                ^ ((y >> i) & (x >> j) & 1)
                                for i, j in pairs) % 2
    return codes


def roots(codes, h, k):
    """Find the 112 roots in the exceptional subspace for each marked pair."""
    z = h + 4*k
    assert 1 <= h < 4 and 1 <= k < 4
    # Two pure area forms are excluded from the mixed summand.
    reps = [x for x in range(16) if x < (x ^ z)]
    anti = [(w >> 16, tuple((w >> x) & 1 for x in reps)) for w in codes
            if not (w >> 16) & 33 and
            all(((w >> x) ^ (w >> (x ^ z))) & 1 == 0 for x in reps)]
    counts = Counter(t for t, _ in anti)
    assert len(counts) == 2 and set(counts.values()) == {16} and 0 in counts
    t, = set(counts) - {0}
    # The mixed form has the specified left and right kernels.
    mat = [[(t >> j) & 1 for j in (1, 2)], [(t >> j) & 1 for j in (3, 4)]]
    assert all(sum(mat[i][j]*((h >> i) & 1) for i in range(2)) % 2 == 0
               for j in range(2))
    assert all(sum(mat[i][j]*((k >> j) & 1) for j in range(2)) % 2 == 0
               for i in range(2))
    planes = [x for a, x in anti if a == 0 and sum(x) == 4]
    f = next(x for a, x in anti if a == t and sum(x) == 2)
    even = [x for x in planes if sum(a*b for a, b in zip(x, f)) % 2 == 0]
    assert len(planes) == 14 and len(even) == 6
    assert all(any(x[i] and x[j] for x in even) for i, j in combinations(range(8), 2))
    return t, 16 + 16*len(even)


def residues():
    """Enumerate even-pairing classes in K/2K for direction (1,0,0)."""
    affine = {sum((((v & m).bit_count()+e) % 2) << v for v in range(8))
              for m, e in product(range(8), range(2))}
    reps = {min(s ^ t for s in affine) for t in range(256)}
    assert len(affine) == len(reps) == 16
    counts = Counter()
    for f, t in product(affine, reps):
        if (f ^ (f >> 1)) & 1:
            continue
        # Modulo 2K one can change t by any affine word, then lift
        # each coordinate independently modulo four.
        norms = set()
        for s in affine:
            u = t ^ s
            norm = f.bit_count()+4*(u & ~f).bit_count()
            norms.add(norm)
        assert {n % 8 for n in norms} in ({0}, {4})
        assert (min(norms) == 4) == (min(norms) % 8 == 4)
        counts[f.bit_count(), (min(norms)//4) % 2] += 1
    return counts


def reduction():
    """Check the chamber identity and the isotropic sequence."""
    e, *b = sp.symbols('e b1:11')
    x, y, m = b[:3]
    a = x+y+m+e
    sq = a*a-sum(t*t for t in b)
    rhs = (2*(x*y-m*m)+(2*x+2*y-m)*e+e*e
           + sum(t*(m-t) for t in b[3:]))
    assert sp.expand(sq-rhs-m*(3*a-sum(b))) == 0
    gram = sp.diag(1, *([-1]*10))
    classes = sp.ones(11, 10)-sp.zeros(1, 10).col_join(sp.eye(10))
    classes[0, :] = sp.ones(1, 10)*3
    assert classes.T*gram*classes == sp.ones(10)-sp.eye(10)
    assert classes.T*gram*sp.Matrix([10]+[3]*10) == 3*sp.ones(10, 1)
    return classes.rank()


if __name__ == '__main__':
    print('Simple and double collisions', pencil())
    print('Decorations', [dict(marks(i)) for i in range(3)])
    code = parity_code()
    print('Code size', len(code))
    print('Marked anti-invariant classes',
          sorted(roots(code, h, k) for h, k in product(range(1, 4), repeat=2)))
    print('Residues by weight and parity', sorted(residues().items()))
    print('Rank of the isotropic sequence', reduction())
