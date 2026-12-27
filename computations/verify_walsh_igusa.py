"""Binary alternating forms, the fifteen incidences and all Picard kernels.

Vectors are four bits. Forms are six bits in lexicographic upper triangular
order. The symplectic pairings are on coordinates 01 and 23. Removing bit 5
by adding KAPPA identifies the quotient with the five low bits.
"""
from collections import Counter, defaultdict
from itertools import combinations

PAIRS = tuple(combinations(range(4), 2))
KAPPA = (1 << 0) | (1 << 5)
VECTORS = range(1, 16)
CLASSES = range(32)


def pairing(form, x, y):
    result = 0
    for bit, (i, j) in enumerate(PAIRS):
        if form & (1 << bit):
            result ^= ((x >> i) & (y >> j)) ^ ((x >> j) & (y >> i))
    return result & 1


def nonsingular(form):
    return all(any(pairing(form, x, 1 << j) for j in range(4))
               for x in VECTORS)


def planes():
    return {frozenset((x, y, x ^ y)) for x, y in combinations(VECTORS, 2)
            if not pairing(KAPPA, x, y)}


def zero_plane(form, plane):
    x, y = sorted(plane)[:2]
    return not pairing(form, x, y)


def six_marks():
    return tuple(f for f in CLASSES if nonsingular(f) and nonsingular(f ^ KAPPA))


def line_support(form):
    return frozenset(x for x in VECTORS if any(
        not pairing(KAPPA, x, y) and pairing(form, x, y) for y in VECTORS
    ))


def kernel_spaces():
    """All subspaces through dimension three, listed once per subspace."""
    previous = {frozenset((0,))}
    yield from previous
    for _ in range(3):
        previous = {sub | frozenset(p ^ v for p in sub)
                    for sub in previous for v in CLASSES if v not in sub}
        yield from previous


def pattern_counts():
    marks = six_marks()
    even = {0} | {a ^ b for a, b in combinations(marks, 2)}
    counts = defaultdict(Counter)
    for kernel in kernel_spaces():
        fibers = Counter(min(a ^ v for v in kernel) for a in marks)
        sizes = tuple(sorted(fibers.values(), reverse=True))
        counts[(sizes, kernel <= even)][fibers[0]] += 1
    return counts


if __name__ == "__main__":
    print("Admissible classes", six_marks())
    print("Number of lines carrying a residue", Counter(
        len(line_support(f)) for f in CLASSES))
    for key, counts in sorted(pattern_counts().items()):
        print("Multiplicities and even kernel", key, "zeros", dict(counts))
