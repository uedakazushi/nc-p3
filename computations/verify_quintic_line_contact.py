"""Translation on a quartic with a trisecant line, two QQ[A] rank proofs."""
from itertools import product
from math import comb
from sympy import QQ, Poly, ring, symbols

R, A = ring("A", QQ)


def check_unit_rank(rows, n):
    # Each new pivot is constant and its row has zeros in all earlier pivots.
    pivots = {}
    for row in sorted(rows, key=len):
        while row:
            x = next((i for i in row if i in pivots), None)
            if x is None:
                break
            factor = row.pop(x)
            for i, v in pivots[x].items():
                new = row.get(i, R.zero) - factor*v
                if new:
                    row[i] = new
                else:
                    row.pop(i, None)
        x = next((i for i, v in row.items() if v.degree() == 0), None)
        if x is not None:
            h = row.pop(x)
            pivots[x] = {i: c.exquo(h) for i, c in row.items()}
    assert len(pivots) == n
    print(f"PASS: {n} independent columns over every specialization")


def divided_rows():
    x, y, z, t = symbols('x y z t')
    divisor = Poly((x-y)*(y-z)*(z-t)*(x*(1+4*t)-t), x, y, z, t)
    equations = {}
    for col in product(range(3), repeat=4):
        for m, k in divisor.terms():
            v = tuple(a+b for a, b in zip(m, col))
            for i, r in enumerate(v):
                value = [6*i**2-A, -3*i, R.one, 0, 0][r]
                if value:
                    row = equations.setdefault((i, v[:i]+v[i+1:]), {})
                    row[col] = row.get(col, R.zero) + R(value*k)
    return [{x: v for x, v in row.items() if v} for row in equations.values()]


def frame(i):
    return [[1, 3*i, A+3*i*i], [0, 1, 3*i], [0, 0, 0, 1], [0, 0, 0, 0, 1]]


def last_frame():
    # X(t) -> (1+4t)^4 X(t/(1+4t))
    return [[sum(x[i]*comb(4-i, k-i)*4**(k-i) for i in range(min(len(x), k+1)))
             for k in range(5)] for x in frame(0)]


def direct_rows():
    frames = [frame(i) for i in range(4)] + [last_frame()]
    for j in range(4):
        coefficients = [{} for _ in range(9)]
        for a, b in product(range(4), repeat=2):
            for k, x in enumerate(frames[j][a]):
                for l, y in enumerate(frames[j+1][b]):
                    row = coefficients[k+l]
                    row[a, b] = row.get((a, b), R.zero) + x*y
        for row in coefficients:
            for u, v in product(range(4), repeat=2):
                yield {indices[-j:]+indices[:-j]: c for (a, b), c in row.items()
                       if c for indices in [(a, b, u, v)]}


if __name__ == '__main__':
    check_unit_rank(divided_rows(), 81)
    check_unit_rank(direct_rows(), 256)
