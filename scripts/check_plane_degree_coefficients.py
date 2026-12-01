#!/usr/bin/env python3
"""Exact binary-form identities for the contracted-end input-plane family.

This checks polynomial identities, not existence of an AS-regular window.
Run from the repository root with Python 3 and SymPy.
"""

import sympy as s


def main():
    x, y = s.symbols("x y")
    beta, sigma, tau = s.symbols("beta sigma tau")
    a00, a01, a02, a10, a11, a12 = s.symbols("a00 a01 a02 a10 a11 a12")
    b00, b01, b10, b11, b20, b21, b30, b31 = s.symbols(
        "b00 b01 b10 b11 b20 b21 b30 b31"
    )
    d2, e2, d3, e3 = s.symbols("d2 e2 d3 e3")
    a0 = a00 * x**2 + a01 * x * y + a02 * y**2
    a1 = a10 * x**2 + a11 * x * y + a12 * y**2
    b0, b1, b2, b3 = (
        b00 * x + b01 * y,
        b10 * x + b11 * y,
        b20 * x + b21 * y,
        b30 * x + b31 * y,
    )
    for name, U, V in (
        ("coincident", x**2, y**2 + beta * x * y),
        ("distinct", (x + y)**2, y**2 + beta * y * (x + y)),
    ):
        a2, a3 = d2 * U + e2 * V, d3 * U + e3 * V
        A0, B0 = -sigma * x**3 + y * a0, tau * x**2 + y * b0
        v = s.cancel(V / y)
        D = a2 * b3 - a3 * b2
        psi = s.Matrix([
            V * D,
            -U * D,
            U * (a1 * b3 - a3 * b1) - v * (A0 * b3 - a3 * B0),
            -U * (a1 * b2 - a2 * b1) + v * (A0 * b2 - a2 * B0),
        ])
        C = s.Matrix([
            [U, V, 0, 0],
            [A0, y * a1, y * a2, y * a3],
            [x**2 * B0, x**2 * y * b1, x**2 * y * b2, x**2 * y * b3],
        ])
        for j in range(4):
            minor = (-1)**j * C[:, [i for i in range(4) if i != j]].det()
            assert s.expand(minor - x**2 * y**2 * psi[j]) == 0
            assert s.Poly(psi[j], x, y).total_degree() == 5
        assert all(s.expand(entry) == 0 for entry in C * psi)
        assert s.Poly(D, x, y).total_degree() == 3
        print(f"PASS {name}: four signed-minor identities and C*Psi=0")
    print("No AS existence or parameter-locus exhaustion is asserted.")


if __name__ == "__main__":
    main()
