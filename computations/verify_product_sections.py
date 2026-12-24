"""Check a pair of quartic models, the residual canonical curve and ten nodes."""
from math import comb

import sympy as sp

from product_sections import node_chart, smoothness_ranks


def main():
    for side in (False, True):
        surface, curve = smoothness_ranks(side)
        assert surface == (220, 220) and curve == (120, 120)
        print("transpose", side, "Jacobian ranks", surface, curve)
    p, common = node_chart()
    assert p.degree() == 10 and p.is_sqf and common == 0
    print("ten reduced pairs with distinct tangent lines:", p.as_expr())
    n = sp.Symbol("n")
    for m in (4, 5, 6):
        hilbert = sum((-1)**i*comb(m, i)*sp.binomial(n+3-i, 3)**2
                      for i in range(m+1))
        expected = {4: 10*n*n+2, 5: 20*n-10, 6: 20}[m]
        assert (sp.expand_func(hilbert)-expected).expand() == 0
    print("Hilbert polynomials 10n^2+2, 20n-10, 20.")


if __name__ == "__main__":
    main()
