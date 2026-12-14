"""Exact character blocks of the integrability ideal in the three positive chambers.

An entry counts monomials once, regardless of the multiplicity of the output
character. Ranks of integer matrices are taken over Q. No radical is needed.
"""
from itertools import combinations, combinations_with_replacement
from math import prod

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_quantum_weight_recursion import CHAMBERS, verify_chambers

X = sp.symbols("x:4")
ZERO = (0,) * 4


def positive_form(lam):
    """Horizontal cubic forms. A word of support size r gives r-1 copies."""
    weights, variables = [], []
    form = [sp.S.Zero] * 4
    for word in combinations_with_replacement(range(4), 4):
        if sum(lam[i] for i in word) <= sum(lam):
            continue
        pivot = word[0]
        for i in sorted(set(word))[1:]:
            v = sp.Symbol(f"a{len(variables)}")
            variables.append(v)
            weights.append(tuple(word.count(p) - 1 for p in range(4)))
            coefficient = prod(X[p] for p in word) * v
            form[i] += coefficient / X[i]
            form[pivot] -= coefficient / X[pivot]
    return weights, variables, form


def relations(variables, form):
    """Index each relation by its lexicographically first variable pair."""
    by_pair = {}
    for a, b, c in combinations(range(4), 3):
        equation = sum(
            form[u] * (form[w].diff(X[v]) - form[v].diff(X[w]))
            for u, v, w in ((a, b, c), (b, c, a), (c, a, b))
        )
        for value in sp.Poly(equation, *X).coeffs():
            polynomial = sp.Poly(value, *variables, domain=sp.ZZ)
            row = {tuple(j for j, n in enumerate(t) for _ in range(n)): int(z)
                   for t, z in polynomial.terms() if z}
            if row:
                assert all(len(t) == 2 for t in row)
                by_pair.setdefault(min(row), []).append(row)
    return by_pair


def block_rank(monomials, by_pair):
    columns = {term: i for i, term in enumerate(monomials)}
    assert len(columns) == len(monomials)
    rows = {}
    for term in columns:
        for pair in set(combinations(term, 2)):
            for relation in by_pair.get(pair, ()):
                rest = list(term)
                for i in pair:
                    rest.remove(i)
                rows[len(rows)] = {
                    columns[tuple(sorted(rest + list(t)))]: c for t, c in relation.items()
                }
    return DomainMatrix(rows, (len(rows), len(columns)), sp.ZZ).rank()


def table(lam):
    weights, variables, form = positive_form(lam)
    by_pair = relations(variables, form)

    def height(w):
        return sum(a * b for a, b in zip(w, lam, strict=True))

    bound = max(map(height, weights))
    assert min(map(height, weights)) >= 1
    layer = {ZERO: [()]}
    for degree in range(1, bound + 1):
        new = {}
        for x, terms in layer.items():
            for i, a in enumerate(weights):
                y = tuple(map(sum, zip(x, a, strict=True)))
                if height(y) <= bound:
                    for term in terms:
                        if not term or term[-1] <= i:
                            new.setdefault(y, []).append(term + (i,))
        layer = new
        inputs = rank = 0
        for weight in set(weights) & layer.keys():
            inputs += len(layer[weight])
            rank += block_rank(layer[weight], by_pair)
        yield degree, inputs, inputs - rank


if __name__ == "__main__":
    verify_chambers()
    expected = (
        [21, 66, 110, 70, 26, 8, 1, 0, 0, 0, 0],
        [21, 62, 101, 67, 32, 16, 10, 4, 2, 1, 0, 0, 0, 0, 0],
        [23, 76, 124, 81, 15, 4, 0, 0, 0, 0, 0, 0],
    )
    for chamber, values in zip(CHAMBERS, expected, strict=True):
        result = list(table(chamber))
        print(chamber, result)
        assert [entry[2] for entry in result] == values
    print("PASS: all output blocks vanish in degrees greater than ten.")
