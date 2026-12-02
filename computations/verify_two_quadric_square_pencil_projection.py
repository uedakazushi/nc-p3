#!/usr/bin/env python3
"""Exact identities for AB-C^2, CE+DF; not a geometric proof."""
import sympy as s

checks = 0


def zero(expr, label):
    global checks
    assert s.cancel(expr) == 0, (label, s.factor(expr))
    checks += 1


def vector_zero(vec, label):
    for i, expr in enumerate(vec):
        zero(expr, f"{label}[{i}]")


a, b, c, d, e, f, g, u, v = s.symbols("a b c d e f g u v")
A, B, C, D, E, F = s.symbols("A B C D E F")
Q1, Q2 = A * B - C**2, C * E + D * F
coords = (A, B, C, D, E, F)
chart = {A: 1, B: c**2, C: c, D: d, E: g*d, F: -g*c}
relations = [
    (C, -A, 0, 0), (D, 0, -A, 0), (B, -C, 0, 0), (0, D, -C, 0),
    (-E, 0, 0, D), (F, 0, 0, C), (0, E, F, 0), (0, F, 0, B),
]
generators = (A, C, D, A * E / D)
for i, row in enumerate(relations):
    expr = sum(s.sympify(x) * y for x, y in zip(row, generators))
    zero(expr.subs(chart, simultaneous=True), f"module relation {i+1}")

ua, uc, ud, ug, va, vc, vd, vg = products = s.symbols("ua uc ud ug va vc vd vg")
reduction = [va-uc, -ud, ua-vc, -vd, -va, vg, vc, ug]
matrix, rhs = s.linear_eq_to_matrix(reduction, products)
assert abs(matrix.det()) == 1
checks += 1
assert rhs == s.zeros(8, 1)
checks += 1

special = {A: u+a, B: u, C: v+c, D: d, E: v, F: f}
q1 = Q1.subs(special, simultaneous=True)
q2 = Q2.subs(special, simultaneous=True)
zero(q2 - (v**2+c*v+d*f), "monic v")
zero(q1+q2-(u**2+a*u-c*v-c**2+d*f), "monic u")

z, w = s.symbols("z w")
pencil = s.hessian(z*Q1+w*Q2, coords)/2
zero(pencil.det()+z**2*w**4/64, "pencil determinant")
assert (s.hessian(Q1, coords)/2).rank() == 3
assert (s.hessian(Q2, coords)/2).rank() == 4
checks += 2


def on_y(values, label):
    for q in (Q1, Q2):
        zero(q.subs(dict(zip(coords, values)), simultaneous=True), label)


on_y((1,c**2,c,d,g*d,-g*c), "A chart")
on_y((c**2,1,c,-c*e/f,e,f), "Pi-prime open")
phi = s.Matrix([c, -e/f, -f])
zero(phi.jacobian((c,e,f)).det()-1/f, "Pi-prime inverse differential")

on_y((1,d**2*f**2/e**2,-d*f/e,d,e,f), "Pi E chart")
phi = s.Matrix([d/e, -d**2*f/e**2, d**2/e])
jac = phi.jacobian((d,e,f)).subs(d, 0)
vector_zero(list(jac-s.Matrix([[1/e,0,0],[0,0,0],[0,0,0]])), "Pi E rank one")

on_y((1,c**2,c,-c*e/f,e,f), "Pi F chart")
phi = s.Matrix([-c/f, -c**2/f, c**2*e/f**2])
jac = phi.jacobian((c,e,f)).subs(c, 0)
vector_zero(list(jac-s.Matrix([[-1/f,0,0],[0,0,0],[0,0,0]])), "Pi F rank one")

on_y((c**2/b,b,c,1,e,-c*e), "R D chart")
phi = s.Matrix([c**2/b,c,c**2*e/b])
jac = phi.jacobian((c,b,e)).subs(c, 0)
vector_zero(list(jac-s.Matrix([[0,0,0],[1,0,0],[0,0,0]])), "R D rank one")

on_y((d**2*f**2/b,b,-d*f,d,1,f), "R E chart")
phi = s.Matrix([d*f**2/b,-f,f**2/b])
jac = phi.jacobian((f,b,d)).subs(f, 0)
vector_zero(list(jac-s.Matrix([[0,0,0],[-1,0,0],[0,0,0]])), "R E rank one")

print(f"PASS: {checks} exact identities/rank checks for the square pencil and residual module.")
print("Geometry, all-centre exclusion, and all-degree cohomology require the manuscript proofs.")
