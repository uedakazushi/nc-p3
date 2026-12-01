"""Check the two line restrictions and support-degree calculation."""
from sympy import Matrix

# The interpolation is homogeneous on a projective line, even if one mark is at infinity.
for pts in [((1, 0), (1, 1), (0, 1)), ((1, 2), (1, -3), (2, 5))]:
    evaluation = Matrix([[s*s, s*t, t*t] for s, t in pts])
    assert evaluation.det() != 0
# Two distinct projective line equations cannot both divide a nonzero linear form.
# Restrict a linear form to x=0 and y=0. The simultaneous restriction is injective.
assert Matrix([[0,1,0], [0,0,1], [1,0,0], [0,0,1]]).rank() == 3
assert 4 - 3 == 1 and 3 - 3 == 0 and 1 + 1 == 2 < 3
print("Three marked evaluations force the quadratic restriction to vanish on each root line.")
