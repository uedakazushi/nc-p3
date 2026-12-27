"""Exact word and graph calculations for the two Eisenstein components Ei_lambda.

Run python3 computations/verify_elliptic_nine.py. No external packages.
An element of Q(q), q^2 + q + 1 = 0, is a pair of rational numbers.
The two embeddings into C are treated at the same time.
"""

from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import product
from typing import NamedTuple


class Scalar(NamedTuple):
    a: Fraction = Fraction(0)
    b: Fraction = Fraction(0)

    def __add__(self, other):
        if isinstance(other, int):
            return Scalar(self.a + other, self.b)
        return Scalar(self.a + other.a, self.b + other.b)

    __radd__ = __add__

    def __neg__(self):
        return Scalar(-self.a, -self.b)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        if isinstance(other, int):
            return Scalar(self.a * other, self.b * other)
        a, b = self
        c, d = other
        return Scalar(a*c - b*d, a*d + b*c - b*d)

    __rmul__ = __mul__

    def __truediv__(self, other):
        if isinstance(other, int):
            return Scalar(self.a / other, self.b / other)
        a, b = other
        c, d = self * Scalar(a-b, -b)
        norm = a*a - a*b + b*b
        return Scalar(c / norm, d / norm)

    def __bool__(self):
        return bool(self.a or self.b)


ZERO = Scalar()
ONE = ZERO + 1
q = Scalar(b=Fraction(1))
LETTERS = ("a", "b", "z")
RELATIONS = (
    {"ab": 1, "ba": -q},
    {"zb": q*q, "za": -1, "az": 1, "bz": -q},
    {"zz": 1, "za": q, "az": -q*q, "ba": q*q, "aa": -1},
)
S = {"aaa": 1, "bbb": -1}
L = {"abb": 1}
H = {"aab": 1, "zaa": (q-1)/3, "bbz": -(1+2*q)/3,
     "bza": -(2+q)/3, "aza": (1-q)/3}
G = {"bza": q, "aza": -1, "abz": -q, "aaz": 1}
PARAMETERS = (S, L, H)
QUOTIENT_BASIS = (
    ("",), LETTERS, ("aa", "ab", "az", "bb", "bz", "za"),
    ("aaa", "aab", "aaz", "abz", "aza", "bbz", "bza"),
    ("aaab", "aaaz", "aabz", "aaza", "abza", "bbza"),
    ("aaabz", "aaaza", "aabza"), ("aaabza",), (),
)


def accumulate(row, key, value):
    total = row.get(key, ZERO) + value
    if total:
        row[key] = total
    else:
        row.pop(key, None)


def eliminate(rows, columns):
    """Use largest-word pivots. Return rewriting rules and free words."""
    rules = {}
    for source in rows:
        row = {k: ZERO + v for k, v in source.items() if v}
        while row:
            pivot = max(row)
            value = row.pop(pivot)
            if pivot not in rules:
                rules[pivot] = {k: -v/value for k, v in row.items()}
                break
            for key, c in rules[pivot].items():
                accumulate(row, key, value*c)
    for pivot in sorted(rules):
        row = rules[pivot]
        for key in list(row):
            if key in rules:
                value = row.pop(key)
                for k, c in rules[key].items():
                    accumulate(row, k, value*c)
    return rules, tuple(k for k in columns if k not in rules)


@cache
def basis(n):
    """B_n = (B_{n-1} tensor V) / image(B_{n-2} tensor relations)."""
    if n < 2:
        return {}, QUOTIENT_BASIS[n]
    cols = [word + x for word in basis(n-1)[1] for x in LETTERS]
    rows = []
    for word, relation in product(basis(n-2)[1], RELATIONS):
        row = {}
        for (x, y), c in relation.items():
            for k, v in normal(word+x).items():
                accumulate(row, k+y, v*c)
        rows.append(row)
    return eliminate(rows, cols)


@cache
def normal(word):
    if len(word) < 2:
        return {word: ONE}
    rules, _ = basis(len(word))
    row = {}
    for k, c in normal(word[:-1]).items():
        term = k + word[-1]
        for key, value in rules.get(term, {term: ONE}).items():
            accumulate(row, key, c*value)
    return row


def multiply(*factors):
    result = {"": ONE}
    for factor in factors:
        if isinstance(factor, str):
            factor = {factor: ONE}
        row = {}
        for u, c in result.items():
            for v, d in factor.items():
                for w, value in normal(u+v).items():
                    accumulate(row, w, c*d*value)
        result = row
    return result


def graph(polynomial):
    """Clear product(q^i*x-1) and reduce y^2 to 1-4*x^3 after evaluation."""
    total = {}
    for word, c in polynomial.items():
        poly = {(0, 0): ZERO + c}
        scalar = ONE
        for letter in word:
            row = defaultdict(Scalar)
            for (i, j), a in poly.items():
                if letter == "z":
                    row[i, j] += a*(1+2*q)/2
                    if j == 0:
                        row[i, 1] += a/2
                    else:
                        row[i, 0] += a/2
                        row[i+3, 0] -= 2*a
                else:
                    shift = int(letter == "b")
                    b = a*scalar if shift else a
                    row[i+1+shift, j] += b*scalar
                    row[i+shift, j] -= b
            poly = row
            scalar *= q
        for key, value in poly.items():
            accumulate(total, key, value)
    return total


def equation():
    row = {}
    for coeff, factors in ((q, (G, G, G)), (3*q*q, (S, H, H)),
                           (9*q, (L, L, H)), (1, (S, S, L))):
        for word, value in multiply(*factors).items():
            accumulate(row, word, value*coeff)
    return row


def quotient(n):
    if n < 3:
        return basis(n)[1]
    rows = (multiply(w, c) for w in basis(n-3)[1] for c in PARAMETERS)
    return eliminate(rows, basis(n)[1])[1]


def normality():
    for c, power in zip(PARAMETERS, (ONE, q, q*q)):
        for x in LETTERS:
            if multiply(c, x) != {w: power*v for w, v in multiply(x, c).items()}:
                return False
    return True


def check_multiplier():
    """Check the cyclic matrix in sections/ternary_direct_cover.tex over Q(q)."""
    A = ((0, 0, q-1), (1-q, 0, q*q-1), (1+2*q, 2+q, 3))
    D = ((-1, q, -q*q), (-1, 0, q), (q, 1, 1))
    indices = range(3)

    def det(rows):
        (a, b, c), (d, e, f), (g, h, i) = rows
        return a*(e*i-f*h) - b*(d*i-f*g) + c*(d*h-e*g)

    assert det(A) == 3*(q-1)
    # The characteristic polynomial is X^3 - q.
    assert not sum(D[i][i] for i in indices)
    assert not sum(D[i][j]*D[j][i] for i, j in product(indices, repeat=2))
    assert det(D) == q
    for i, j, k in product(indices, repeat=3):
        x, y, z = LETTERS[i], LETTERS[j], LETTERS[k]
        left = sum(r.get(x+y, 0)*row[k] for r, row in zip(RELATIONS, A))
        right = sum(r.get(y+z, 0)*sum(d*a for d, a in zip(D[i], row))
                    for r, row in zip(RELATIONS, A))
        assert not left-right, x+y+z


def main():
    check_multiplier()
    assert all(not graph(p) for p in (*RELATIONS, G))
    assert multiply(G) and normality()
    assert tuple(quotient(n) for n in range(8)) == QUOTIENT_BASIS
    assert multiply("aaa", "aaz") != multiply("aaz", "aaa")
    assert not equation()
    assert all(len(basis(n)[1]) == (n+1)*(n+2)//2 for n in range(10))
    print("Verified graph, normality, quotient, noncommutativity and degree-nine equation.")
    print("Quotient dimensions", [len(quotient(n)) for n in range(8)])


if __name__ == "__main__":
    main()
