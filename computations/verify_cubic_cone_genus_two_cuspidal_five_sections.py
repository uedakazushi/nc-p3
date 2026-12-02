#!/usr/bin/env python3
"""Exact coordinate checks for the cuspidal j=d=1 five-section model.

2026-12-02 / v1.
Run from the repository root:
    python3 computations/verify_cubic_cone_genus_two_cuspidal_five_sections.py

Thirteen unspecialized-parameter polynomial identities verify the input
chart and successive weak transforms. The general dimension, skew-line
and projection statements are proved in
sections/sectional_seventeen_cubic_cone_genus_two_joint_five_sections.tex.
These checks do not certify a window, all-degree AS regularity, or novelty.
"""

import sympy as sp

s, t, u, v, z, r, eta, w, c = sp.symbols("s t u v z r eta w c")
U, V = sp.symbols("U V")
aa, ab = sp.symbols("aa ab")
bb = sp.symbols("b0:4")
cc = sp.symbols("c0:4")
A, B, C = sp.symbols("A B C")
ell = s - r * t
a1 = aa * s + ab * t
b3 = sum(bb[i] * s ** (3 - i) * t**i for i in range(4))
c3 = sum(cc[i] * s ** (3 - i) * t**i for i in range(4))
f = a1 * U**2 + ell * b3 * U * V + t**2 * ell**2 * c3 * V**2
count = 0


def check(name, expr):
    global count
    assert sp.expand(expr) == 0, name
    count += 1


joint = f.subs({s: 1, V: 1, U: u})
check("joint_value", joint.subs({u: 0, t: 0}))
check("joint_kernel_direction", sp.diff(joint, t).subs({u: 0, t: 0}))
q0 = f.subs({s: r + z, t: 1, V: 1, U: u})
check("double_value", q0.subs({u: 0, z: 0}))
check("double_fibre_derivative", sp.diff(q0, u).subs({u: 0, z: 0}))
check("double_base_derivative", sp.diff(q0, z).subs({u: 0, z: 0}))

terminal = sp.cancel(joint.subs(u, t**2 * z) / t**2)
check("joint_terminal_constant", terminal.subs(t, 0) - bb[0] * z - cc[0])
check(
    "joint_terminal_linear",
    sp.diff(terminal, t).subs(t, 0)
    - (bb[1] - r * bb[0]) * z
    - cc[1]
    + 2 * r * cc[0],
)

q02 = sum(
    coeff * u**i * z**j
    for (i, j), coeff in sp.Poly(q0, u, z).terms()
    if i + j == 2
)
check(
    "double_quadratic_jet",
    q02
    - (aa * r + ab) * u**2
    - b3.subs({s: r, t: 1}) * u * z
    - c3.subs({s: r, t: 1}) * z**2,
)

Z = t**2 * ell * V
f_j0 = f.subs({bb[0]: 0, bb[1]: 0, cc[0]: 0, cc[1]: 0})
check(
    "joint_zero_relative_quadratics",
    f_j0
    - a1 * U**2
    - (bb[2] * s + bb[3] * t) * U * Z
    - (cc[2] * s + cc[3] * t) * Z**2,
)
kernel_f = f_j0.subs(
    {aa: A, ab: -r * A, bb[2]: B, bb[3]: -r * B,
     cc[2]: C, cc[3]: -r * C}
)
check("combined_kernel_factor", kernel_f - ell * (A * U**2 + B * U * Z + C * Z**2))
kernel_q0 = kernel_f.subs({s: r + z, t: 1, U: u, V: 1})
Q = A * u**2 + B * u * z + C * z**2
check("combined_kernel_cubic", kernel_q0 - z * Q)
first = sp.cancel(kernel_q0.subs(u, z * v) / z**2)
check("first_double_blowup", first - z * (A * v**2 + B * v + C))
last = sp.cancel(first.subs({v: c + eta, z: eta**2 * w}) / eta**2)
check("root_near_terminal", last - w * (A * (c + eta)**2 + B * (c + eta) + C))

print(f"PASS: {count} exact polynomial identities; r is unspecialized.")
