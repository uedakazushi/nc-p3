"""Schur rank over Q[b] at the central extension of an involutive cubic.

The manuscript proves the reduction to this pencil and the inclusion in the
bielliptic septic component Bi_7. Neither regularity nor component membership is sampled.
"""
from itertools import product
import sympy as sp

b = sp.Symbol("b")
words = list(product(range(4), repeat=4))


def coefficient(word):
    """Alternating insertion of r into the ternary tensor twisted in slot 1."""
    if word.count(3) != 1:
        return 0
    position = word.index(3)
    triple = word[:position] + word[position+1:]
    symmetric = {(0, 0, 0): 1, (0, 1, 1): 1,
                 (1, 1, 1): b, (1, 2, 2): 1}
    return (-1)**(position + (triple[1] == 2)) * symmetric.get(tuple(sorted(triple)), 0)


def kernel(matrix):
    basis = sp.Matrix.hstack(*matrix.nullspace())
    assert basis.shape == (16, 10) and (matrix*basis).is_zero_matrix
    assert all(value.is_polynomial(b) for value in basis)
    free = list(basis.T.rref()[1])
    assert len(free) == 10 and basis[free, :].det().is_nonzero
    return basis.T.tolist()


def tangent_rows():
    rows = []
    for i, j, k, l in [(0, 1, 2, 3), (1, 2, 3, 0)]:
        order = (i, j, k, l)
        cut = sp.Matrix(16, 16, [
            coefficient(tuple(w[order.index(a)] for a in range(4))) for w in words])
        # A constant 6-minor proves that the kernels have no jump.
        columns = list(cut.rref()[1])
        indices = list(cut.T.rref()[1])
        assert len(columns) == 6 and cut[indices, columns].det().is_nonzero
        for u, v in product(kernel(cut.T), kernel(cut)):
            row = {}
            for w in words:
                value = u[4*w[i]+w[j]] * v[4*w[k]+w[l]]
                if value:
                    row[w] = value
            rows.append(row)
    return rows


def rank_by_units(rows):
    """Eliminate only by nonzero constants. Never invert b or a polynomial."""
    rank = 0
    while True:
        choices = [(len(row), j, word)
                   for j, row in enumerate(rows)
                   for word, value in row.items() if value.is_Rational and value != 0]
        if not choices:
            break
        _, j, word = min(choices)
        pivot = rows.pop(j)
        rank += 1
        for row in rows:
            if word not in row:
                continue
            multiple = row[word] / pivot[word]
            for w, value in pivot.items():
                entry = sp.expand(row.get(w, 0) - multiple*value)
                if entry:
                    row[w] = entry
                else:
                    row.pop(w, None)
    assert not any(rows)
    return rank


def check_change():
    c, x, s, h, y = sp.symbols("c x s h y")
    u, v, w = x+h, x-h, c*x-s
    form = c*(u**3+v**3+w**3) + 6*u*v*w
    a = c*(c**3+8)
    reduced = sp.Poly(sp.cancel(form.subs(x, y + (c**3+2)*s/a)), y, s, h)
    assert reduced.coeff_monomial(y**3) == a.expand()
    assert sp.cancel(reduced.coeff_monomial(y*s**2)-12*(c**3-1)/a) == 0
    assert reduced.coeff_monomial(h**2*s) == 6
    assert set(reduced.monoms()) == {(3, 0, 0), (1, 2, 0), (0, 3, 0), (0, 1, 2)}
    # On the commuting triple (r,s,h), write x'=x+b*s/2.
    # The two relations are x^2+s^2 and xs+sx+b*s^2-h^2.
    assert sp.expand((x+b*s/2)**2 - (-1-b**2/4)*s**2 - b*h**2/2
                     - (x**2+s**2) - b*(2*x*s+b*s**2-h**2)/2) == 0


if __name__ == "__main__":
    check_change()
    equations = tangent_rows()
    assert len(equations) == 200 and rank_by_units(equations) == 190
    print("PASS: Q[b], two constant-rank cuts, 190 unit pivots, 10 zero rows; Hesse and septic changes.")
