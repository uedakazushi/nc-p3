#!/usr/bin/env python3
"""Exact identities for the residual Ulrich module and disjoint projection.

Only the explicit algebra is checked here.  The MCM/reflexive identification,
all-centre argument and cubic-support dimension bounds are manuscript proofs.
No finite Frobenius or AS existence claim is made by this calculation.
"""

from sympy import Matrix, expand, symbols, sympify


def main():
    aa, bb, cc, dd, ee, ff, gg = symbols("A B C D E F G")
    alpha, gamma, delta, eta = symbols("alpha gamma delta eta")
    parametrization = {
        aa: alpha**2, bb: -gamma * delta, cc: alpha * gamma,
        dd: alpha * delta, ee: eta * delta, ff: -eta * gamma,
        gg: alpha * eta,
    }
    generators = Matrix([aa, cc, dd, gg])
    relations = [
        (cc, -aa, 0, 0), (dd, 0, -aa, 0), (bb, dd, 0, 0), (0, dd, -cc, 0),
        (-ee, 0, 0, dd), (ff, 0, 0, cc), (0, ee, 0, bb), (0, 0, -ff, bb),
    ]
    for index, relation in enumerate(relations, 1):
        expression = (Matrix([relation]) * generators)[0]
        assert expand(expression.subs(parametrization, simultaneous=True)) == 0
        print(f"PASS residual module linear relation {index}")

    u, v = symbols("u v")
    rows = []
    special = {aa: u, bb: u, cc: v, dd: 0, ee: v, ff: 0}
    for relation in relations:
        coefficients = [expand(sympify(entry).subs(special, simultaneous=True)) for entry in relation]
        rows.append([entry.coeff(u) for entry in coefficients]
                    + [entry.coeff(v) for entry in coefficients])
    determinant = Matrix(rows).det()
    assert determinant == -1
    print("PASS eight-product elimination matrix determinant = -1")

    a, b, d, e = symbols("a b d e")
    pairing = Matrix([
        [0, 0, 0, 1], [0, 0, 1, a],
        [0, 1, 0, e], [1, a, e, a * e + b * d],
    ])
    assert pairing.det() == 1
    print("PASS quartic fibre Frobenius pairing determinant = 1")
    print("Verified 8 linear identities and 2 determinant identities.")


if __name__ == "__main__":
    main()
