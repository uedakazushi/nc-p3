"""Sixfold scheme intersection. Exact Hilbert numerators in fifteen variables."""
from functools import cache
from itertools import combinations, combinations_with_replacement

import sympy as s

T = s.Symbol('T')


def minimal(ms):
    keep = []
    for m in sorted(set(ms), key=sum):
        if not any(all(a <= b for a, b in zip(u, m)) for u in keep):
            keep.append(m)
    return tuple(sorted(keep))


@cache
def numerator(ms):
    # Exact sequence for a variable X: ideal plus (X), and colon by X.
    # Return the numerator over (1-T)^15.
    if not ms:
        return s.S.One
    if not any(ms[0]):
        return s.S.Zero
    i = max(range(15), key=lambda j: sum(bool(m[j]) for m in ms))
    residual = minimal(m[:i]+(max(0, m[i]-1),)+m[i+1:] for m in ms)
    deletion = tuple(m for m in ms if not m[i])
    return s.expand((1-T)*numerator(deletion)+T*numerator(residual))


def main():
    assert __debug__
    v = s.symbols("x y z")
    quad = [u*w for u, w in combinations_with_replacement(v, 2)]
    p = {(i, j): s.Symbol(f"p{i}{j}") for i, j in combinations(range(6), 2)}
    grad = [s.Matrix([g.diff(u) for u in v]) for g in quad]
    f = sum((a*grad[i].cross(grad[j]) for (i, j), a in p.items()), s.zeros(3, 1))
    m = s.Matrix([[s.Poly(g, *v).coeff_monomial(w) for g in f] for w in quad])
    assert m.reshape(18, 1).jacobian(list(p.values())).rank() == 15
    assert sum(g.diff(u) for g, u in zip(f, v)) == 0
    quadrics = [p[i, j]*p[k, l]-p[i, k]*p[j, l]+p[i, l]*p[j, k]
                for i, j, k, l in combinations(range(6), 4)]
    cubics = [m[list(rows), :].det() for rows in combinations(range(6), 3)]
    q = m[:2, :2].det()
    assert q != 0
    values = []
    for extra, count in [([], 72), ([q], 128)]:
        gb = s.groebner(quadrics+cubics+extra, *p.values(), order="grevlex", domain=s.QQ)
        assert len(gb.polys) == count
        gens = minimal(g.LM(order=gb.order).exponents for g in gb.polys)
        assert len(gens) == count
        h = numerator(gens)
        values.append(h)
        print(count, s.factor(h), flush=True)
    expected = [1, 0, -15, 15, 84, -207, 66, 342, -567, 386, -99, -21, 18, -3]
    assert values[0] == sum(a*T**i for i, a in enumerate(expected))
    assert values[1] == s.expand((1-T**2)*values[0])
    assert s.cancel(values[0]/(1-T)**8).subs(T, 1) == 36
    print("PASS over QQ: regular quadric on the whole affine cone, degree 36")


if __name__ == "__main__":
    main()
