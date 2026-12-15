"""Geometric SL stability of a four-finite Frobenius window over Q.

Use the 256-entry input format of finite_rank_recognition.py.
See sections/edge_stability_test.tex. Stability does not certify AS.
"""
import argparse
import json
from pathlib import Path

import sympy as sp
from flint import fmpq_mat

from finite_rank_recognition import I, maximal_minors, monomials, recognize, reduction, sparse


def operators(edge):
    """Regular representation on cubics divided by a nonvanishing linear form cubed."""
    ix = {w: i for i, w in enumerate(monomials(4))}
    free, image = reduction(({ix[w]: c for w, c in f.items()}
                             for f in maximal_minors(edge)), len(ix))
    if len(free) != 20:
        raise ValueError("Expected a finite Frobenius edge")
    mats = [fmpq_mat(20, 20) for i in I]
    for i in I:
        for j, w in enumerate(monomials(3)):
            for k, c in image[ix[tuple(sorted(w+(i,)))]].items():
                mats[i][k, j] = c
    form = next(m for m in moment_curve(mats, 61) if m.det())
    inv = form.inv()
    return [inv*m for m in mats]


def moment_curve(mats, count):
    for t in range(count):
        yield mats[0] + t*(mats[1] + t*(mats[2] + t*mats[3]))


def trace(m):
    return sum(m[j, j] for j in range(m.nrows()))


def supports(mats):
    """One entry per conjugacy class. Only length >=8 needs coordinates."""
    t = sp.Symbol("t")
    direct = fmpq_mat(20, 20)
    # Pair each cubic with every cubic, caching the 84 degree-six traces.
    cache = {}
    for i, w in enumerate(monomials(3)):
        for j, v in enumerate(monomials(3)):
            key = tuple(sorted(w+v))
            if key not in cache:
                cache[key] = trace(sp.prod(mats[k] for k in key))
            direct[i, j] = cache[key]
    count = direct.rank()
    for m in moment_curve(mats, 1+3*count*(count-1)//2):
        chi = sp.Poly.from_list([sp.Rational(str(a)) for a in reversed(m.charpoly().coeffs())],
                                t, domain=sp.QQ)
        p = chi.sqf_part()
        if p.degree() == count:
            break
    else:
        raise ArithmeticError("No separating form")
    moments = []
    power = fmpq_mat(20, 20)
    for j in range(20):
        power[j, j] = 1
    for j in range(count):
        moments.append([sp.Rational(str(trace(power*z))) for z in mats])
        power = power*m
    for poly, n in chi.factor_list()[1]:
        if n < 8:
            yield poly.degree(), int(n), None, None
            continue
        if poly.degree() == 1:
            field = sp.QQ
            root = field.convert(-poly.nth(0)/poly.nth(1))
        else:
            field = sp.QQ.alg_field_from_poly(poly)
            root = field.unit
        # Divide the square-free polynomial by t-root.
        coeff = field.zero
        deriv = field.zero
        point = [field.zero]*4
        for j in reversed(range(count)):
            coeff = coeff*root + field.convert(p.nth(j+1))
            deriv = deriv*root + coeff
            for k in I:
                point[k] += coeff*field.convert(moments[j][k])
        yield poly.degree(), int(n), field, [v/(field.convert(n)*deriv) for v in point]


def kernel(rows, width, field):
    """Right kernel over Q or the exact residue field."""
    pivots = {}
    for vec in rows:
        row = list(vec)
        for j, pivot in pivots.items():
            if row[j]:
                row = [a-row[j]*b for a, b in zip(row, pivot)]
        j = next((k for k, a in enumerate(row) if a), None)
        if j is not None:
            pivots[j] = [a/row[j] for a in row]
    out = []
    for i in range(width):
        if i in pivots:
            continue
        v = [field.zero]*width
        v[i] = field.one
        for j, row in reversed(pivots.items()):
            v[j] = -sum((a*b for a, b in zip(v, row)), field.zero)
        out.append(v)
    return out


def point_test(edge, field, p):
    zero, one = field.zero, field.one
    unit = [[one if j == i else zero for i in I] for j in I]
    rows = [[(divmod(k, 4), field.convert(sp.Rational(str(a)))) for k, a in r.items()]
            for r in edge]

    def prod(x, y):
        return [sum((a*x[i]*y[j] for (i, j), a in row), zero) for row in rows]

    def chart(v):
        omit = next(i for i in I if v[i])
        return [unit[i] for i in I if i != omit]

    q, = kernel(zip(*(prod(p, v) for v in unit)), 4, field)
    left, right = chart(p), chart(q)
    columns = [prod(v, q) for v in left]+[prod(p, v) for v in right]
    tangent = kernel(zip(*columns), 6, field)
    dim = len(tangent)
    if dim != 2:
        return {"tangent": dim, "direction": "0111" if dim == 3 else None}

    def combine(a, basis):
        return [sum((x*y for x, y in zip(a, col)), zero) for col in zip(*basis)]

    pairs = [(combine(v[:3], left), combine(v[3:], right)) for v in tangent]
    quad = []
    for rel in kernel(columns, 6, field):
        def value(i, j):
            return sum((x*y for x, y in zip(rel, prod(pairs[i][0], pairs[j][1]))), zero)
        quad.append([value(0, 0), value(0, 1)+value(1, 0), value(1, 1)])
    rank = 3-len(kernel(quad, 3, field))
    out = {"tangent": 2, "quadrics": rank, "direction": "0112" if not rank else None}
    if rank != 1:
        return out
    a, b, c = next(v for v in quad if any(v))
    if b*b != 4*a*c:
        return out
    line = [-b, 2*a] if a else [one, zero]
    flags = []
    for side, pt in enumerate((p, q)):
        vectors = [z[side] for z in pairs]
        basis = [pt, combine(line, vectors), vectors[0 if a else 1]]
        basis.append(next(u for u in unit if not kernel(basis+[u], 4, field)))
        flags.append(basis)
    ranks = [6-len(kernel((prod(x, y) for i, x in enumerate(flags[0])
                           for j, y in enumerate(flags[1]) if i+j <= bound), 6, field))
             for bound in (2, 3, 4)]
    out["flag_ranks"] = ranks
    if ranks == [2, 4, 5]:
        out["direction"] = "0123"
    return out


def classify(w):
    profile = recognize(w, profile=True)
    if profile != {"dimension": 0, "length": 20}:
        return {"not_four_finite": profile}
    edge = [sparse(v) for v in w.columnspace()]
    points = []
    for degree, length, field, p in supports(operators(edge)):
        info = {"degree": int(degree), "length": length, "direction": None}
        if field is not None:
            info.update(point_test(edge, field, p))
        points.append(info)
    return {"stable": all(not z["direction"] for z in points), "orbits": points}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path)
    entries = json.loads(parser.parse_args().file.read_text())
    if (not isinstance(entries, list) or len(entries) != 256 or
            not all(type(a) in (str, int) for a in entries)):
        parser.error("Expected 256 integers or rational strings")
    print(json.dumps(classify(sp.Matrix(16, 16, [sp.Rational(a) for a in entries]))))
