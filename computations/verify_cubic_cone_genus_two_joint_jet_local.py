#!/usr/bin/env python3
"""Exact local checks for the cuspidal joint-jet research note.

These calculations check formal local models only.  They do not certify
membership in the twelve-section space with its prescribed global cluster,
an integral octic image, a marked window, or an AS-regular algebra.

Run from the repository root with Python 3 and SymPy:
    python computations/verify_cubic_cone_genus_two_joint_jet_local.py
"""

import sympy as s


checks = 0


def zero(name, expression):
    global checks
    numerator = s.together(expression).as_numer_denom()[0]
    if s.expand(numerator) != 0:
        raise AssertionError(f"{name}: {s.factor(numerator)}")
    checks += 1


def equal(name, actual, expected):
    zero(name, actual - expected)


def terminal_jet():
    """Adapt the constant basis to a=(1,0,0,0), d=(0,1,0,0)."""
    lam = s.symbols("l0:4")
    c = s.Matrix(s.symbols("C0:4"))
    e = s.Matrix(s.symbols("E0:4"))
    a = s.Matrix([1, 0, 0, 0])
    d = s.Matrix([0, 1, 0, 0])
    w0 = -lam[1] / lam[0]
    first = c * w0 + e
    w1 = -sum(lam[i] * first[i] for i in range(4)) / lam[0]
    g0 = a * w0 + d
    g1 = a * w1 + first
    derivative = g1 - g1[1] * g0
    zero("constant plane equation", sum(lam[i] * g0[i] for i in range(4)))
    zero("first plane equation", sum(lam[i] * g1[i] for i in range(4)))
    for i in (2, 3):
        equal(f"normal projective derivative {i}", derivative[i], first[i])
    zero("dependent projective derivative", lam[0] * derivative[0]
         + lam[2] * first[2] + lam[3] * first[3])
    equal("affine normalization coordinate", derivative[1], 0)


def simple_models():
    u, t, w = s.symbols("u t w")
    models = ([u, u**2, t**2, t**3],
              [u, u**2, t**2, t**4 + t**5])
    expected = ([w, t**2 * w**2, 1, t],
                [w, t**2 * w**2, 1, t**2 + t**3])
    value = [u, u**2, 0, 0]
    for j, (f, g) in enumerate(zip(models, expected)):
        for i in range(4):
            equal(f"model {j} value {i}", f[i].subs(t, 0), value[i])
            zero(f"model {j} transverse jet {i}", s.diff(f[i], t).subs(t, 0))
            equal(f"model {j} weak transform {i}",
                  f[i].subs(u, t**2 * w) / t**2, g[i])
        equal(f"model {j} nonzero terminal first jet",
              s.diff(g[3], t).subs(t, 0), 1 - j)


def double_model():
    u, t, c, b, a = s.symbols("u t c b a")
    q = u * t + t**2
    g = u**2 - c * q
    w_relation = c**2 * t**3 - u**3 + c * (c + 1) * u * t**2
    v_relation = c**2 * t**4 - c * (c + 2) * u**2 * t**2 + u**4
    zero("old cubic coordinate elimination", w_relation + (u + c * t) * g)
    zero("old quadratic coordinate elimination",
         v_relation - (u**2 + c * u * t - c * t**2) * g)

    # Keep a general input plane; c is an affine function of u and v=t^2.
    lam = s.symbols("l0:4")
    affine_c = -(lam[1] + lam[2] * u + lam[3] * t**2) / lam[0]
    plane = lam[0] * u**2 + q * (lam[1] + lam[2] * u + lam[3] * t**2)
    equal("general plane equation", lam[0] * g.subs(c, affine_c), plane)
    zero("general plane cubic elimination",
         (w_relation + (u + c * t) * g).subs(c, affine_c))
    zero("general plane quartic elimination",
         (v_relation - (u**2 + c * u * t - c * t**2) * g).subs(c, affine_c))

    tangent = c * a**2 + c * a - 1
    square_slopes = c**2 * b**2 - c * (c + 2) * b + 1
    equal("squared tangent slopes", s.resultant(tangent, b - a**2, a), square_slopes)
    equal("distinct tangent slopes", s.discriminant(tangent, a), c * (c + 4))
    equal("contact-two discriminant", s.discriminant(square_slopes, b), c**3 * (c + 4))

    x0, x1, x2, x3 = s.symbols("X0:4")
    quintic = x1 * (x2**2 - x0 * x3)**2 - x0**2 * x2**2 * x3
    parametrization = {x0: u**2, x1: q, x2: u * q, x3: t**2 * q}
    zero("quintic image equation", quintic.subs(parametrization))
    equal("rational inverse u", (x2 / x1).subs(parametrization), u)
    equal("rational inverse t",
          ((x2**2 - x0 * x3) / (x0 * x2)).subs(parametrization), t)
    equal("image degree", s.Poly(quintic, x0, x1, x2, x3).total_degree(), 5)
    equal("primitive linear equation in X1",
          s.gcd((x2**2 - x0 * x3)**2, x0**2 * x2**2 * x3), 1)


if __name__ == "__main__":
    terminal_jet()
    simple_models()
    double_model()
    print(f"PASS: {checks} exact local identities; no global-window assertion.")
