"""Test the reconstructed old coordinates on the pair-line Schubert family."""
from itertools import combinations_with_replacement
from random import Random

import sympy as sp
from verify_octic_adjoint_centre_test import POINTS, monomials, product, rank, residue


def main():
    x, y, u = sp.symbols("x y u")
    def vanishing_basis(degree, points):
        mons = [x**a*y**b for a, b in monomials(degree)]
        evaluation = sp.Matrix([[m.subs({x:px, y:py}) for m in mons] for px, py in points])
        return [sum(a*m for a, m in zip(v, mons)) for v in evaluation.nullspace()]
    rng = Random(14641)
    def combination(forms):
        return sp.expand(sum(rng.randrange(1,20)*f for f in forms))
    quartics = vanishing_basis(4, POINTS)
    cubics = vanishing_basis(3, POINTS[2:])
    assert len(quartics) == 7 and len(cubics) == 4
    inputs = [sp.expand((x-2*y)*combination(cubics)) for _ in range(2)]
    inputs += [combination(quartics) for _ in range(2)]
    def on_line(f):
        return sp.Poly(f.subs({x:2*u, y:u}), u)
    def coeffs(f):
        return [f.nth(i) for i in range(3)]
    divisor = sp.Poly(u*(u-1), u)
    projected = [on_line(f).exquo(divisor) for f in inputs[2:]]
    assert all(f.degree() == 2 for f in projected) and sp.gcd(*projected).is_one
    pencil = sp.Matrix([coeffs(f) for f in projected])
    normal, = pencil.nullspace()
    def modular(f):
        return {idx:residue(c) for idx, c in sp.Poly(f, x, y).terms()}
    source = [modular(f) for f in inputs]
    ranks = []
    for point in POINTS[2:]:
        conics = vanishing_basis(2, [point])
        constraint = sp.Matrix([coeffs(on_line(f)) for f in conics])*normal
        old = [sum(a*f for a, f in zip(v, conics)) for v in constraint.T.nullspace()]
        assert len(old) == 4
        forms = [modular(f) for f in old]
        terms = monomials(10)
        rows = []
        for a, b in combinations_with_replacement(source, 2):
            pair = product(a, b)
            outputs = [product(pair, f) for f in forms]
            for i, j in combinations_with_replacement(range(4), 2):
                blocks = [[0] * len(terms) for _ in forms]
                blocks[i] = [outputs[j].get(m, 0) for m in terms]
                if i != j:
                    blocks[j] = [outputs[i].get(m, 0) for m in terms]
                rows.append([entry for block in blocks for entry in block])
        ranks.append(rank(rows))
    assert ranks == [100] * 6, ranks
    print("PASS: pair-line quartics, all six reconstructed old centres excluded;",
          "symmetric map ranks modulo 1009", ranks)


if __name__ == "__main__":
    main()
