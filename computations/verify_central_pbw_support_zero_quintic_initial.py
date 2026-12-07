"""Compute the degree-five dimension of the quartic initial ideal modulo quadrics."""

import sympy as sp

from verify_central_pbw_support_zero_quartic_exclusion import quartic_representatives


def compute():
    x = sp.symbols("x0:21")
    products = [variable * quartic for quartic in quartic_representatives(x).values()
                for variable in x]
    # Each paired flat has a line (v,u,w) and two choices of omitted mixed variable.
    paired_flats = [
        ((1, 4, 9, 17, 18, 20), (4, 18), -8, -4),
        ((2, 5, 7, 14, 15, 19), (5, 15), 4, -4),
        ((3, 6, 8, 10, 11, 12), (6, 11), 4, 8),
    ]
    rows = []
    for group, mixed, u_ratio, w_ratio in paired_flats:
        for omitted in mixed:
            active = (0, *(index for index in group if index != omitted))
            substitutions = {variable: (variable if i in active else 0)
                             for i, variable in enumerate(x)}
            substitutions[x[13]] = u_ratio * x[0]
            substitutions[x[16]] = w_ratio * x[0]
            variables = [x[i] for i in active]
            terms = [sp.Poly(product.subs(substitutions, simultaneous=True),
                             *variables).as_dict() for product in products]
            monomials = set().union(*terms)
            rows.extend([term.get(monomial, 0) for term in terms]
                        for monomial in sorted(monomials))
    assert sp.Matrix(rows).rank() == 72
    print("Quartic multiples modulo the quadrics span dimension 72 in degree five.")


if __name__ == "__main__":
    compute()
