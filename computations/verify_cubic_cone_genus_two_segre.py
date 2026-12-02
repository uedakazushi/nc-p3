#!/usr/bin/env python3
"""Segre identities for the nodal nonflex family and the nodal flex form.

2026-12-02 / v1.  Run:
    python computations/verify_cubic_cone_genus_two_segre.py

Assume a != 0 and c=1+a^3 != 0.  The kernel is
((t-a)U,(1+t^3)V,tV,t^2V), descent lambda=1/a, and the four centres are
(-a,infinity),(-a,0),(a^-2,0),(a^-2,1).  We check all parameter identities,
including nonvanishing basis minors with only these allowed exclusions.
The a=1 specialization is also compared with the original six sections.
Separately the normalized flex form b0=-1,v=1,lambda=-1 is checked: its
four-centre split cluster has slopes epsilon=1, eta=0.

This is a formula checker, not a proof of coverage by these coordinates,
the sheaf comparison, the twenty-mark bound, or the full geometric theorem.
It does not reimplement the 216 by 100 operator or select a four-input W.
"""

import json

import sympy as s

from cubic_cone_genus_two_coefficients import INPUT_KEYS, t, U, V

a = s.symbols("a", nonzero=True)
w, c = a**-2, 1+a**3
R0, R1, v0, v1, v2 = s.symbols("R0 R1 v0 v1 v2")


def zero(expression):
    return s.cancel(expression) == 0


R = s.Matrix([U, (t+a)*(t-w)*V])
v = s.Matrix([(t+a)*U-c*t*V, t*(t-w)*V,
              (t-w)*(t**2+w*t+a**2)*V])
products = s.Matrix([r*q for r in R for q in v])
coefficients = s.Matrix([[s.Poly(q, t, U, V).coeff_monomial(t**k*U**(2-j)*V**j)
                          for j, k in INPUT_KEYS] for q in products])
columns = [INPUT_KEYS.index(key) for key in [(0, 1), (1, 2), (1, 3),
                                            (2, 3), (2, 4), (2, 5)]]
assert zero(coefficients[:, columns].det()+c)
for F in products:
    polynomial = s.Poly(F, U, V)
    aa, bb, dd = [s.Poly(polynomial.coeff_monomial(m), t)
                   for m in [U**2, U*V, V**2]]
    assert zero(aa.nth(0)-a*aa.nth(1))
    assert zero(bb.nth(0)+bb.nth(3))
    assert zero(dd.nth(0)-dd.nth(5)/a)
    for q, uu, vv in [(-a, 1, 0), (-a, 0, 1), (w, 0, 1), (w, 1, 1)]:
        assert zero(F.subs({t: q, U: uu, V: vv}))
# After descent, the evaluations d(-a),d(w) are independent on <t,t^2>,
# and the third remaining evaluation has a(t)'s coefficient a+w=c/a^2.
assert zero(s.Matrix([[-a, a**2], [w, w**2]]).det()+c/a**3)
assert zero(a+w-c/a**2)

L = v2-(2*a+w)*v1
M = v2+(2*a-w)*v1
K0, T0 = R1*v0-R0*M, R1*v1
K, T = c*(T0-w*K0), (a-w)*K0+c*T0
C = s.Matrix([[0, K, T], [K, M, 0], [T, 0, -L]])
delta = L*K**2-M*T**2
assert zero(C.det()-delta)
assert set((i+j, k+l+m) for (i, j, k, l, m), q in
           s.Poly(delta, R0, R1, v0, v1, v2).terms()) == {(2, 3)}
linear_KT = s.Matrix([[s.diff(K, R0), s.diff(K, R1)],
                     [s.diff(T, R0), s.diff(T, R1)]])
assert zero(linear_KT.det()-2*a*c*M*v1)
assert zero(s.discriminant(delta, R0)-16*a**2*c**2*L*M**3*R1**2*v1**2)
# Primitivity is uniform on a*c != 0: any common coefficient divisor must
# divide M*v1, by the invertibility of the preceding linear change.
assert zero(delta.subs(v2, -(2*a-w)*v1)
            + 4*a*c**2*R1**2*v1*(v1-w*v0)**2)
assert zero(delta.subs(v1, 0)-4*a*w*v2*(R1*v0-R0*v2)**2)
assert zero(M-L-4*a*v1)

pull = dict(zip([R0, R1, v0, v1, v2], list(R)+list(v)))
Lp, Mp, Kp, Tp = [s.factor(q.subs(pull, simultaneous=True)) for q in [L, M, K, T]]
assert zero(Lp-(t-w)*(t-a)**2*V)
assert zero(Mp-(t-w)*(t+a)**2*V)
assert zero(Kp-c*t*(t+a)**2*(t-w)*V**2)
assert zero(Tp-c*t*(t+a)*(t-w)*(t-a)*V**2)
assert zero(delta.subs(pull, simultaneous=True))
assert not zero(Kp-Tp)
recovered_t = s.cancel(a*(Kp+Tp)/(Kp-Tp))
assert recovered_t == t
assert zero((recovered_t+a)*(recovered_t-w)*R[0]/R[1]-U/V)

eta = s.Matrix([R0*M*L, R1*M*L, -K*L, T*M])
kappa = s.Matrix([(t-a)*U, (1+t**3)*V, t*V, t**2*V])
B = s.Matrix([[1, 0, 0, 0], [0, 1, -a**2, -w],
              [0, 0, c*a, -c], [0, 0, c*a, c]])
common = (t-w)**2*(t-a)*(t+a)**2*V**2
assert zero(B.det()-2*a*c**2)
assert all(zero(q) for q in eta.subs(pull, simultaneous=True)-common*B*kappa)
assert all(zero(q) for q in C*s.Matrix([M*L, -K*L, T*M])-s.Matrix([-delta, 0, 0]))

# Original a=1 basis, retained as an exact normalization check.
z = s.Matrix([(t+1)*U**2-2*t*U*V, (t+1)*U**2-2*t**2*U*V,
              (1-t**3)*U*V, (t-t**3)*V**2, (t**2-t**4)*V**2,
              (t**5-t**2-t+1)*V**2])
half = s.Rational(1, 2)
change = s.Matrix([[1, 0, 0, 0, 0, 0], [half, -half, 0, 0, 0, 0],
                   [0, 0, -1, 0, 0, 0], [half, -half, -1, 2, 0, 0],
                   [0, 0, 0, 1, -1, 0], [0, 0, 0, 1, 0, 1]])
assert change.det() == -1
assert all(zero(q) for q in products.subs(a, 1)-change*z)

# The flex form is separate; it is not obtained by substituting c=0 above.
Rf = s.Matrix([U, (t-1)**2*V])
vf = s.Matrix([(t-1)*U-t*V, t*(t-1)*V, (t**3-1)*V])
flex_products = s.Matrix([r*q for r in Rf for q in vf])
flex_coefficients = s.Matrix([[s.Poly(q, t, U, V).coeff_monomial(t**k*U**(2-j)*V**j)
                               for j, k in INPUT_KEYS] for q in flex_products])
assert flex_coefficients[:, columns].det() == -1
for F in flex_products:
    polynomial = s.Poly(F, U, V)
    aa, bb, dd = [s.Poly(polynomial.coeff_monomial(m), t)
                   for m in [U**2, U*V, V**2]]
    assert aa.nth(0)+aa.nth(1) == 0
    assert bb.nth(0)+bb.nth(3) == 0
    assert dd.nth(0)+dd.nth(5) == 0
    assert aa.eval(1) == dd.eval(1) == 0
    assert aa.diff().eval(1)+bb.eval(1) == dd.diff().eval(1) == 0
# d(1),d'(1) are independent on <t,t^2>; the third condition contains a'.
assert s.Matrix([[1, 1], [1, 2]]).det() == 1
Lf, Mf = v2-3*v1, v2+v1
K0f, T0f = R1*v0-R0*Lf, R1*v1
Kf, Tf = 2*K0f-T0f, T0f
Cf = s.Matrix([[0, Kf, Tf], [Kf, Mf, 0], [Tf, 0, -Lf]])
deltaf = Lf*Kf**2-Mf*Tf**2
assert zero(Cf.det()-deltaf)
assert set((i+j, k+l+m) for (i, j, k, l, m), q in
           s.Poly(deltaf, R0, R1, v0, v1, v2).terms()) == {(2, 3)}
assert zero(s.discriminant(deltaf, R0)-16*Lf**3*Mf*R1**2*v1**2)
flex_content = s.Poly(s.gcd_list(s.Poly(deltaf, R0, R1).coeffs()),
                     v0, v1, v2, domain=s.QQ).monic()
assert flex_content.as_expr() == 1  # The integer gcd is the unit 4 in QQ.
assert Cf.subs({R0: 1, R1: 0, v2: 3*v1}) == s.diag(0, 4*v1, 0)
pullf = dict(zip([R0, R1, v0, v1, v2], list(Rf)+list(vf)))
Lfp, Mfp, Kfp, Tfp = [s.factor(q.subs(pullf, simultaneous=True))
                       for q in [Lf, Mf, Kf, Tf]]
assert zero(Lfp-(t-1)**3*V)
assert zero(Mfp-(t-1)*(t+1)**2*V)
assert zero(Kfp+t*(t-1)**2*(t+1)*V**2)
assert zero(Tfp-t*(t-1)**3*V**2)
assert zero(deltaf.subs(pullf, simultaneous=True))
assert not zero(Kfp+Tfp)
flex_recovered_t = s.cancel((Kfp-Tfp)/(Kfp+Tfp))
assert flex_recovered_t == t
assert zero((flex_recovered_t-1)**2*Rf[0]/Rf[1]-U/V)
etaf = s.Matrix([R0*Mf*Lf, R1*Mf*Lf, -Kf*Lf, Tf*Mf])
kappaf = s.Matrix([(t+1)*U, (1+t**3)*V, t*V, t**2*V])
Bf = s.Matrix([[1, 0, 0, 0], [0, 1, -1, -1],
               [0, 0, -1, 1], [0, 0, 1, 1]])
commonf = (t-1)**4*(t+1)*V**2
assert Bf.det() == -2
assert all(zero(q) for q in etaf.subs(pullf, simultaneous=True)-commonf*Bf*kappaf)
assert all(zero(q) for q in Cf*s.Matrix([Mf*Lf, -Kf*Lf, Tf*Mf])-s.Matrix([-deltaf, 0, 0]))

print(json.dumps({
    "status": "PASS", "parameter_conditions": "a != 0, 1+a^3 != 0",
    "six_product_coefficient_minor": "-(1+a^3)",
    "original_a1_basis_change_determinant": -1,
    "surface_bidegree": [2, 3], "symmetric_determinant_identity": True,
    "primitive_binary_quadratic_discriminant": "16*a^2*(1+a^3)^2*L*M^3*R1^2*v1^2",
    "kernel_change_determinant": "2*a*(1+a^3)^2",
    "rational_inverse": ["t=a*(K+T)/(K-T)", "U/V=(t+a)*(t-a^-2)*R0/R1"],
    "flex_form": {"six_product_minor": -1, "kernel_change_determinant": -2,
                  "surface_bidegree": [2, 3], "split_cluster_slopes": [1, 0],
                  "binary_discriminant": "16*L^3*M*R1^2*v1^2",
                  "rational_inverse": ["t=(K-T)/(K+T)", "U/V=(t-1)^2*R0/R1"]},
    "scope": "rational-function identities for these nodal forms; geometric proof is separate",
}, indent=2))
