"""Check the projected scroll at the node and its exceptional intersection chain."""
from sympy import Matrix, symbols

w, t, a, b = symbols("w t a b")
kernel = Matrix([1-a*w,t-b*w,w*t,w*t**2])
tangent = Matrix.hstack(kernel, kernel.diff(t), kernel.diff(w)).subs(t,0)
assert tangent[3,:] == Matrix.zeros(1,3)
assert tangent[:3,:].det().expand() == b*w
node = tangent.subs(w,0)
assert node.rank() == 2 and node[:,1]*b+node[:,2]+a*node[:,0] == Matrix.zeros(4,1)
E,F,i,j = [Matrix.eye(4)[:,x] for x in range(4)]
form = Matrix([[-1,1,0,0],[1,0,0,0],[0,0,-1,0],[0,0,0,-1]])
chain = Matrix.hstack(E-i,i-j,F-i)
assert chain.T*form*chain == Matrix([[-2,1,0],[1,-2,1],[0,1,-1]])
assert (E+2*F-i-j).T*form*chain == Matrix.zeros(1,3)
print("PASS: constant ruling tangent, non-axial null direction, and the three exceptional contractions")
