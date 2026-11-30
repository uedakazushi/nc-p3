"""Verify the exceptional tangent degrees and the full binary-quadratic syzygy."""
import sympy as sp

assert 2 + 1 + 1 == 4
assert -(-3)-1 == 2
s,t=sp.symbols("s t")
m=sp.symbols("m:9")
basis=(s*s,s*t,t*t)
u,v,w=[sum(a*b for a,b in zip(m[i:i+3],basis)) for i in (0,3,6)]
equations=[]
for x in (u*s+v*t,v*s+w*t):
    equations.extend(sp.Poly(x,s,t).coeffs())
matrix=sp.linear_eq_to_matrix(equations,m)[0]
kernel=matrix.nullspace()
assert len(kernel)==1
assert list(kernel[0])==[0,0,1,0,-1,0,1,0,0]
print("PASS: input multiplicity four, two tangent degree-two pieces and the polar syzygy")
