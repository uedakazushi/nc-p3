"""Images of the infinitesimal frame changes on the two Segre slices.

All ranks are computed modulo 109 at the samples specified in
sections/product_witnesses.tex. The upper bounds in characteristic zero
come from stabilizers and, in the septic case, from an incidence variety.
"""
from itertools import combinations, product

import sympy as sp
from flint import nmod_mat

from sklyanin_model import relations
from steiner_bundles import unit
from verify_elliptic_fixed_ore import add, points

P = 109
CUTS = (
    (5, -21, 9, -17, 21, 22, -14, -1, 10, 25),
    (26, 3, 27, 2, -20, 31, 10, 26, 8, 29),
    (1, -11, 30, 12, 2, -1, -3, -13, 29, 12),
    (9, -27, -12, -5, -12, 2, 0, 26, -28, 16),
    (7, 24, 16, 12, -4, 21, 23, -14, 28, -11),
)


def skew(i, j):
    return unit(i, j)-unit(j, i)


def sym(i, j):
    return unit(i, j)+unit(j, i)


def reduce_scalar(x):
    x = sp.sympify(x)
    return int(x.p)*pow(int(x.q), -1, P) % P


def orthogonal(rows, n=4):
    if not rows or any(len(row) != n*n for row in rows):
        raise ValueError("wrong matrix size")
    matrix = nmod_mat([[reduce_scalar(x) for x in row] for row in rows], P)
    red, rank = matrix.rref()
    pivots = [next(i for i in range(n*n) if red[j, i]) for j in range(rank)]
    basis = []
    for i in range(n*n):
        if i not in pivots:
            vector = [0]*(n*n)
            vector[i] = 1
            for j, h in enumerate(pivots):
                vector[h] = -int(red[j, i]) % P
            basis.append(sp.Matrix(n, n, vector))
    return basis


def variation(rel, cuts=CUTS):
    if len(rel) != 6 or any(m.shape != (4, 4) for m in rel):
        raise ValueError("expected six relations")
    system = orthogonal(rel)
    if len(system) != 10:
        raise ValueError("relations not independent")
    if len(cuts) != 5 or any(len(row) != 10 for row in cuts) or nmod_mat(cuts, P).rank() < 5:
        raise ValueError("expected five independent rows")
    selected = [sum((c*m for c, m in zip(row, system, strict=True)), sp.zeros(4))
                for row in cuts]
    rel = [r.applyfunc(reduce_scalar) for r in rel]
    rows = []
    for f in selected+system:
        for r in rel:
            rows.append(list(map(int, f*r.T))+list(map(int, r.T*f)))
    return tuple(nmod_mat(rows[:k*6], P).rank() for k in (4, 5, 15))


def exceptional():
    a, d, e = sp.Rational(135, 4), sp.Rational(265, 12), -sp.Rational(825, 6)
    weights = (-5, -1, 3, 7)
    corr = {(0, 3): (-a+2*d)*unit(0, 0), (1, 2): a*unit(0, 0),
            (1, 3): d*sym(0, 1), (2, 3): d*unit(1, 1)+e*unit(0, 0)}

    def term(i, j):
        return weights[i]*sym(i, j-1)/2 if j > 0 else sp.zeros(4)

    return [skew(i, j)-term(i, j)+term(j, i)-corr.get((i, j), sp.zeros(4))
            for i, j in combinations(range(4), 2)]


def triple(i):
    """Negative, reflection and Walsh meeting at (2,1)."""
    m, n = sp.Rational(2*i, 3), sp.Rational(4*i, 3)
    thick = sp.Matrix([[2, 1, 1, i], [1, 2, -i, -1], [1, -i, m, n], [-i, 1, -n, -m]])
    thin = sp.Matrix([[1, -i, 1, i], [-i, -1, -i, 1], [1, -i, 1, i], [-i, -1, -i, 1]])
    out = []
    for color, matrix in enumerate([thick, thick.T, thin, thin.T]):
        for k in range(2 if color < 2 else 1):
            row = sp.zeros(4)
            for x in range(4):
                y = x ^ color
                row[x, y] = (-1 if x & 1 and y & 2 else 1)*matrix[x, k]
            out.append(row)
    return out


def arms(matrix):
    rel = [skew(0, 1), skew(2, 3)]
    for i, j in product(range(2), repeat=2):
        row = unit(i, 2+j)
        for k, l in product(range(2), repeat=2):
            row -= matrix[2*i+j, 2*k+l]*unit(2+l, k)
        rel.append(row)
    return rel


def order_three(w):
    curve = [None, *points(P)]
    t = (3, 30)
    if t not in curve or add(t, add(t, t, P), P) not in [(0, 1), (0, P-1)]:
        raise ArithmeticError("wrong elliptic translation")
    rows = []
    for x in curve:
        y = add(t, None if x is None else (w*x[0] % P, x[1]), P)
        l = (0, 0, 1) if x is None else (1, *x)
        r = (0, 0, 1) if y is None else (1, *y)
        rows.append([a*b % P for a in l for b in r])
    return ([sp.diag(m, 0) for m in orthogonal(rows, 3)]
            + [skew(3, i) for i in range(3)])


def samples():
    yield "L", [unit(i, j)-q*unit(j, i) for (i, j), q in
                zip(combinations(range(4), 2), (1, 1, 1, 2, 3, 5), strict=True)]
    yield "Q", ([skew(0, 1)]+[unit(2, j)-h*unit(j, 2) for j, h in enumerate([2, 3])]
                + [h*unit(3, j)-unit(j, 3) for j, h in enumerate([2, 3])]
                + [unit(3, 2)-6*unit(2, 3)-unit(0, 0)-unit(0, 1)-unit(1, 1)])
    yield "N", [sp.Matrix(4, 4, row) for row in relations(1, 2, 3)[0].tolist()]
    central = [skew(3, j) for j in range(3)]
    yield "P", central+[unit(j, j)+skew((j+1) % 3, (j+2) % 3)+(j+1)*unit(3, 3)
                        for j in range(3)]
    plane = [skew(i, j) for i, j in combinations(range(3), 2)]
    yield "S", plane+[skew(3, i)+unit(i, i)+sym((i+1) % 3, (i+2) % 3) for i in range(3)]
    yield "E", exceptional()
    yield "W/B/negative", triple(33)
    yield "mixed", [skew(0, 1), sym(0, 2), 2*unit(0, 3)-unit(3, 0),
                    unit(1, 1)+unit(2, 2), skew(1, 3), skew(2, 3)]
    yield "extra", arms(sp.Matrix([[3, 0, 0, 1], [0, -1, -3, 0],
                                   [0, -3, 1, 0], [1, 0, 0, -3]]))
    w = 45
    yield "isolated", arms(sp.Matrix([[1, w, -1, 0], [0, 0, w, 0],
                                      [0, -w*w, -1, 0], [0, w, -1, 1]]))
    h = unit(2, 2)+2*unit(0, 1)
    yield "septic", plane+[skew(3, 0)-unit(1, 1)-h, sym(3, 1)-3*unit(0, 0)-2*h,
                           unit(3, 3)-5*unit(0, 0)-7*unit(1, 1)-4*h]
    for i in (33, 76):
        yield "op"+str(i), central+[unit(1, 1)-unit(0, 0)-unit(3, 3),
                                    i*unit(1, 2)+unit(2, 1), i*skew(0, 1)+unit(2, 2)]
    for w in (45, 63):
        yield "I"+str(w), order_three(w)


if __name__ == "__main__":
    for name, rel in samples():
        print(name, *variation(rel))
