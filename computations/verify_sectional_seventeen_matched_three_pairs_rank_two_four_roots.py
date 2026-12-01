"""Check the norm and evaluation factors for a double cover, including a branch."""
from sympy import Matrix, symbols, expand, factor

z, a, u, v = symbols("z a u v")
# On the affine cover t²=z use the basis (1,t). Each row is one section.
# Two arbitrary quadratics in t, alphabetized by their coefficients.
alpha, beta, gamma, delta, epsilon, eta = symbols("alpha beta gamma delta epsilon eta")
quadratic_evaluation = Matrix([[alpha + gamma*z, beta], [delta + eta*z, epsilon]])
# Multiplication by the linear form t-a, on row coordinates in (1,t).
multiply = Matrix([[-a, 1], [z, -a]])
assert expand(multiply.det() - (a*a - z)) == 0
assert multiply.subs({a: 0, z: 0}).rank() == 1
assert quadratic_evaluation.det().as_poly(z).degree() == 1
# An arbitrary invertible pair of old linear sections contributes a constant.
old_evaluation = Matrix([[1, u], [v, 1 + u*v]])
assert old_evaluation.det() == 1
jacobian = Matrix([[z + 3, 2*z + 7], [z, 4*z + 1]])
input_side = jacobian * quadratic_evaluation * multiply
old_block = -input_side * old_evaluation.inv()
assert expand(old_block.det() - jacobian.det() * (a*a - z) * quadratic_evaluation.det()) == 0
assert all(entry.as_poly(z).degree() <= 2 for entry in old_block)
print("Verified the degree 2+1+1 determinant and its norm at a branch point.")
