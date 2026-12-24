"""Verify a plane sextic with ten nodes and its quartic and septic systems."""
from itertools import combinations_with_replacement

import sympy as sp

from coble_sections import (
    PLANE, a, node_basis, p, plane_equations, plane_order, sextic_map, span_rank, u,
)


def main():
    conic, _, k = sextic_map()
    assert sp.gcd_list(list(k)) == 1
    assert max(sp.degree(f, u) for f in k) == 6
    assert conic.dot(k).expand() == 0
    relation = sp.Matrix([[sp.Poly(u**i*f, u).nth(j) for f in k for i in range(3)]
                          for j in range(9)])
    assert relation.rank() == 8
    gb = node_basis()
    assert [g.LM().exponents for g in gb.polys] == [(1, 0), (0, 10)]
    polynomial = sp.Poly(gb.polys[-1].as_expr(), a).clear_denoms(convert=True)[1]
    assert polynomial.is_sqf
    assert sp.gcd(polynomial, sp.Poly(gb.reduce(a**2-4*p)[1], a)).degree() == 0
    print("ten distinct secants, unique quadratic syzygy:", polynomial.as_expr())

    quartics, sextic, septics, decic = plane_equations()
    assert span_rank(quartics) == 5 and span_rank(septics) == 6
    assert span_rank([f*sextic for f in quartics]+[decic]) == 6
    assert sextic.total_degree() == 6 and decic.total_degree() == 10
    assert sp.Poly(sextic.as_expr().subs(dict(zip(PLANE, k))), u).is_zero
    assert plane_order(sextic, gb) == 2 and plane_order(decic, gb) == 3
    assert all(plane_order(q, gb) >= 1 for q in quartics)
    assert all(plane_order(q, gb) >= 2 for q in septics)
    print("Bordiga quartics, Coble sextic, six septics and a decic through the ten centers.")

    assert sum(septics[i]*septics[i+3] for i in range(3)).is_zero
    assert span_rank([f*g for f, g in combinations_with_replacement(septics, 2)]) == 20
    assert all(f.rem(sextic).is_zero for f in septics[:3])
    assert span_rank([f.rem(sextic) for f in septics[3:]]) == 3
    print("Klein quadric: rank 20 for 21 products. Three multiples of the sextic.")


if __name__ == "__main__":
    main()
