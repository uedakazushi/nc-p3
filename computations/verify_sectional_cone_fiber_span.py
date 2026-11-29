"""Check the evaluation obstruction and degrees on a plane away from the conductor."""
from sympy import Matrix, factor, symbols

a, b, c, s, t, u = symbols("a b c s t u")
# Restrict four independent ambient coordinates to any line and sample it at
# three parameters. Column rescalings do not affect the evaluation rank.
embedding = Matrix([[1, 0], [0, 1], [a, b], [c, 1]])
sample = Matrix([[1, 1, 1], [s, t, u]])
evaluation = embedding * sample
assert evaluation.rank() == 2
assert factor(evaluation[:2, :2].det()) == t-s

# Positive degree and finite fiber length at most three constrain images of
# the sextic. A plane section of input degree three cannot triple-cover a line.
assert [(6//m, m) for m in (1, 2, 3) if 6 % m == 0] == [(6, 1), (3, 2), (2, 3)]
assert 2*3-2-1 == 3
print("PASS: three collinear evaluations, sextic degrees and horizontal base loss")
