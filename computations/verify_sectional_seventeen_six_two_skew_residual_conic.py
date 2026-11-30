"""Verify the residual determinant and the rank-two doubled-line normal form."""
import sympy as sp

r, s, t, scaling = sp.symbols("r s t scaling")
w = sp.Matrix([r, -s, 0, t])
p = sp.eye(4)[:, 3]
# The upper block has w^T B^{-1} w = -rs on the residual line.
block = sp.Matrix([[0, 2, 0], [2, 0, 0], [0, 0, 1]])
B = sp.diag(block, 0)
for matrix in (B, B + p * p.T):
    N = w*w.T + scaling*matrix
    residual = scaling*matrix.det() + (w.T*matrix.adjugate()*w)[0]
    assert sp.expand(N.det() - scaling**3*residual) == 0
N = w*w.T + r*s*B
assert (N*p).subs(t, 0) == sp.zeros(4, 1)
assert sp.expand(N.det() + 4*(r*s)**3*t**2) == 0
assert N.subs(t, 0).rank() == 2
v = block.inv()*w[:3, :].subs(t, 0)
assert N.subs(t, 0)*v.col_join(sp.zeros(1, 1)) == sp.zeros(4, 1)
assert v.jacobian([r, s]).rank() == 2
print("PASS: residual quadratic, rank-three block square and rank-two line and nonconstant kernel direction")
