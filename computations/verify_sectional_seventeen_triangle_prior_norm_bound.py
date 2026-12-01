"""Check the generic residual curves used to bound exceptional conic cuts."""
import sympy as sp

import verify_sectional_seventeen_matched_five_symmetric_flag_obstructions as flags


def representative(f):
    return sp.Poly(f, flags.x, flags.y, modulus=flags.prime).as_expr()


def check_curves(layout):
    x, y, z = flags.x, flags.y, sp.Symbol("z")
    prime = flags.prime
    near, through, unused = layout
    f, _ = flags.data(near, through, unused)
    b = y-x*x
    line = y-5*x
    tangent = x-3*y if through else x-3
    cubic = sp.cancel(f[2]/tangent)
    points = [flags.b1, flags.b2, flags.b3]
    directions = [(1, 2), (1, 4), (3, 1) if through else (0, 1)]
    for i, (point, direction) in enumerate(zip(points, directions)):
        differential = y if i < 2 else x
        evaluate = lambda h: int(h.subs({x: point[0], y: point[1]})) % prime
        ratio = (evaluate(sp.diff(f[2], differential))
                 * pow(evaluate(sp.diff(f[0], differential)), -1, prime)) % prime
        residual = sp.Poly(representative(cubic-ratio*line*b), x, y, modulus=prime)
        if i < 2:
            secant = sp.Poly(y*point[0]-x*point[1], x, y, modulus=prime)
            conic, remainder = sp.div(residual, secant)
            assert remainder.is_zero and conic.total_degree() == 2
            homogenized = sp.Poly(conic.as_expr(), x, y).homogenize(z).as_expr()
            assert int(sp.hessian(homogenized, (x, y, z)).det()) % prime
            assert all(int(poly.as_expr().subs({x:3, y:1})) % prime for poly in (conic, secant))
            other = points[1-i]
            assert int(secant.as_expr().subs({x: other[0], y: other[1]})) % prime
        else:
            # At c the homogeneous cubic is T3(x,y)+z*T2(x,y).
            # Coprime binary coefficient forms make it absolutely irreducible.
            binary = {k: sum(coeff*x**a*y**b for (a, b), coeff in residual.terms()
                             if a+b == k) for k in range(4)}
            assert binary[0] == binary[1] == 0
            assert binary[2] != 0 and binary[3] != 0
            assert sp.gcd(sp.Poly(binary[2], x, y, modulus=prime),
                          sp.Poly(binary[3], x, y, modulus=prime)).total_degree() == 0

        # Multiplicities in the strict-exceptional basis after removing V_i.
        for j, (base, dr) in enumerate(zip(points, directions)):
            weights = (int(j < 2)+int(i == j), int(j < 2)-int(i == j))
            expected = (0, int(i == j == 2))
            assert exceptional_coefficients(residual, base, dr, weights) == expected
        cs = [(flags.c, (1,5), (2,1))] if near else [
            (flags.c, (1,5), (2,)), (flags.d, (1,5), (1,))]
        for base, dr, weights in cs:
            assert exceptional_coefficients(residual, base, dr, weights) == (0,)*len(weights)


def exceptional_coefficients(poly, point, direction, weights):
    s, t = sp.symbols("s t")
    normal = (0, 1) if direction[0] else (1, 0)
    coords = [a+s*(d+t*n) for a, d, n in zip(point, direction, normal)]
    terms = sp.Poly(poly.as_expr().subs(dict(zip((flags.x, flags.y), coords)), simultaneous=True),
                    s, t, modulus=flags.prime).terms()
    first = min(i for (i, j), _ in terms)
    excess = [first-weights[0]]
    if len(weights) == 2:
        total = min(i+j for (i, j), _ in terms)
        excess.append(total-sum(weights))
    return tuple(excess)


if __name__ == "__main__":
    for i in (0, 2, 3):
        check_curves(flags.layouts[i])
    assert [3*3*e*e for e in (3, 2)] == [81, 36]
    print("Verified the three residual decompositions and norm-degree bounds 81 and 36.")
