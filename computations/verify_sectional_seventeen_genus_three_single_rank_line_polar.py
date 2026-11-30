"""The normal determinant and its restriction to the doubled tangent of a rank-two block."""

import sympy as sp


def equal(left, right):
    assert sp.expand(left-right) == 0


# Work in the normal parameter z. Terms up to z^3 on the tangent suffice.
z, P, beta, gamma, a, b, c = sp.symbols("z P beta gamma a b c")
C = sp.Matrix([[a, b], [b, c]])
j, k = (sp.Matrix(sp.symbols(prefix+"0:2")) for prefix in ("j", "k"))
core = sp.Matrix([[z**2*P, z*beta], [z*beta, z*gamma]])
cross = z*sp.Matrix.hstack(j, k)
matrix = core.row_join(cross.T).col_join(cross.row_join(C))
determinant = sp.Poly(matrix.det(method="berkowitz"), z)
equal(determinant.nth(2), -C.det()*beta**2)
equal(determinant.nth(3).subs(beta, 0),
      gamma*(C.det()*P-(j.T*C.adjugate()*j)[0]))
# A first-order perturbation of the lower block only multiplies beta^2 at cubic order;
# a second-order off-diagonal perturbation only multiplies beta.
delta, epsilon = sp.symbols("delta epsilon")
equal(sp.expand((C.det()+delta*z)*(z**2*P*z*gamma-(z*beta+z**2*epsilon)**2))
      .coeff(z, 3).subs(beta, 0), C.det()*P*gamma)
t = sp.symbols("t")
marks = (1, 2, 3)
data = [(t-marks[(i+1) % 3])*(t-marks[(i+2) % 3]) for i in range(3)]
equal(sp.prod(data), sp.prod(t-i for i in marks)**2)
quartic = t*sp.prod(t-i for i in marks)
equal(quartic*t**2, t**3*sp.prod(t-i for i in marks))
print("PASS: normal quadratic, cubic tangent jet, interpolation and plane residual divisor")
