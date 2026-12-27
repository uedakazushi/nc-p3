"""Cycle relations for the 180 gluing choices over six ordered branch points.

The variables a,b,e,f are coordinates after sending the marked pair S to
zero and infinity.  A flag (S,a,b,T) singles out a on the first triple and b
on the second.  The irreducible binomials have the form a*b**2 - e**2*f.
Only the normalization formula and polynomial identities use SymPy.
"""
from collections import defaultdict
from itertools import combinations, permutations

from sympy import factor as simplify_product, symbols

LABELS = tuple(range(6))
POINTS = ((0, 1), (1, 0), (45, 4), (2, 1), (3, 1), (5, 1))


def vanishing_permutations(power):
    """Evaluate a*b^power = e^power*f in every frame at one six-point sample."""
    def bracket(i, j):
        x, y = POINTS[i]
        u, v = POINTS[j]
        return x * v - y * u

    def numerator(s, t, a, b, e, f):
        return (bracket(a, s) * bracket(b, s)**power
                * bracket(e, t)**power * bracket(f, t))

    return {(s, t, a, b, e, f) for s, t, a, b, e, f in permutations(LABELS)
            if numerator(s, t, a, b, e, f) == numerator(t, s, a, b, e, f)}


def flags():
    for s, t, a, b, e, f in permutations(LABELS):
        if s < t and e < f:
            yield ((s, t), a, b, (e, f))


def cycles():
    """Group four flags sharing S and an unordered matching of its complement."""
    grouped = defaultdict(list)
    for flag in flags():
        pair, a, b, other = flag
        grouped[pair, tuple(sorted((tuple(sorted((a, b))), other)))].append(flag)
    return grouped


def incidences():
    """At a binomial divisor the two vanishing flags differ by a double swap."""
    edges = defaultdict(list)
    for flag in flags():
        pair, a, b, (e, f) = flag
        for u, v in ((e, f), (f, e)):
            key = (pair, tuple(sorted(((a, b), (v, u)))))
            edges[key].append(flag)
    return edges


def binary_rank(rows):
    """Rank of the incidence rows given as sets of nonzero column indices."""
    pivots = {}
    for row in rows:
        row = set(row)
        while row:
            i = min(row)
            if i not in pivots:
                pivots[i] = row
                break
            row ^= pivots[i]
    return len(pivots)


def cut_rows():
    # Coordinates of the first three ordered points are 0, 1, infinity.
    # Ignore constant brackets and keep each varying difference as a column.
    differences = [ij for ij in combinations(LABELS, 2)
                   if 2 not in ij and ij[1] >= 3]
    return {pair: {ij for ij in differences if len(set(ij) & set(pair)) == 1}
            for pair in combinations(LABELS, 2)}


def gluing(a, b, e, f):
    p, q = a * b, e * f
    return (-a * (b-e)**2 * (b-f)**2 * (p*b-q*e) * (p*b-q*f)
            / ((a-b) * (b**2-q)**2 * (p-q)**3))


def original(a, b, e, f):
    # Change to the earlier frame with b at infinity, e at zero and f at one.
    t = (f-b) / (f-e)
    s = e * t / b
    u = (a-e) * t / (a-b)
    d = s*t - u*(s+t-1)
    g = -u*(s*s+s*t+t*t-s-t) + s*t*(s+t-1)
    h = -u*(s*s+s*t+t*t-2*s-2*t+1) + s*t*(s+t-2)
    return (s-u)*(t-u)*g*h / ((s+t-1)**2 * d**3)


def factor(a, b, e, f):
    """Signed factor in the product of the four gluing functions."""
    p, q = a*b, e*f
    r = 1
    for x in (a, b):
        for y in (e, f):
            r *= (x-y)**2 * (p*x-q*y)
    return (r / ((a-b)*(e-f)*(p-q)**6 * (a*a-q)*(b*b-q)*(e*e-p)*(f*f-p)))


def identities():
    a, b, e, f, lam = symbols('a b e f lam')
    g = gluing(a, b, e, f)
    r = factor(a, b, e, f)
    prod = g * gluing(b, a, e, f) * gluing(e, f, a, b) * gluing(f, e, a, b)
    # Cancelling ratios before expansion keeps the polynomial sizes small.
    for left, right in (
        (original(a, b, e, f), g), (prod, a*b*e*f*r**2),
        (factor(b, a, e, f), -r), (factor(e, f, a, b), r),
        (factor(1/a, 1/b, 1/e, 1/f), a*b*e*f*r),
        (factor(lam*a, lam*b, lam*e, lam*f), r/lam**2),
        (gluing(1/a, 1/b, 1/e, 1/f), g), (gluing(a, b, f, e), g),
    ):
        yield simplify_product(left / right)


if __name__ == '__main__':
    print('flags, cycles, factors:', len(list(flags())), len(cycles()), len(incidences()))
    print('stabilizer and involutions:', len(vanishing_permutations(2)),
          len(vanishing_permutations(1)))
    print('two ranks:', binary_rank(incidences().values()), binary_rank(cut_rows().values()))
    print('identity ratios:', list(identities()))
