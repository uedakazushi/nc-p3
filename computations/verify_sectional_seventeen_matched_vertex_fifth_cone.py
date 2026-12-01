"""Check the fifth-jet determinant and the two binary interpolation ranks."""
from itertools import permutations
import sympy as sp

t, w = sp.symbols("t w")
r, s, h, j, k, l = sp.symbols("r s h j k l")
second = sp.Matrix([[r,h,j],[h,s,k],[j,k,l]])
matrix = t*sp.diag(0,0,w) + t**2*second
det = sp.Poly(matrix.det(),t)
assert all(det.nth(i)==0 for i in range(5))
assert sp.expand(det.nth(5)-w*(r*s-h**2))==0
u,v,c,d=sp.symbols("u v c d",nonzero=True)
block=sp.Matrix([[c*u*v,d*u*v],[d*u*v,d**2*u*v/c]])
assert block*sp.Matrix([-d/c,1])==sp.zeros(2,1)
rank_zero=sp.Poly((t**2*second).det(),t)
assert all(rank_zero.nth(i)==0 for i in range(6))
lagrange=[(t-1)*(t-2)/2, -t*(t-2), t*(t-1)/2]
assert sp.diag(*[f.diff(t).subs(t,0) for f in lagrange[1:]]).rank()==2
binary=sp.Matrix([[1,t],[t,t+2*t**2]])
binary_det=sp.factor(binary.det())
assert binary_det.subs(t,0)==0 and sp.diff(binary_det,t).subs(t,0)!=0
print("Schur fifth coefficient, squarefree pivot reduction, and binary derivative ranks verified.")
# A border transverse to the rank-one block already gives a nonzero cubic minor.
a,b,g=sp.symbols("a b g")
border=sp.Matrix([[a,b,g],[b,1,0],[g,0,0]])
assert sp.expand(border.det() + g**2) == 0

"""Border rank and divisor capacity for a rank-zero axial derivative."""
import sympy as sp

a, b, c, d = sp.symbols('a b c d')
border = sp.Matrix([[a,b,c,d],[b,1,0,0],[c,0,0,0],[d,0,0,0]])
assert border.det() == 0
assert border.extract([0,1,2],[0,1,2]).det() == -c**2
assert border.extract([0,1,3],[0,1,3]).det() == -d**2
# If (1,v,w,z) is a kernel vector, the bottom rows force c=d=0,v=-b.
v, w = sp.symbols('v w')
kernel_test = border.subs({c:0,d:0}) * sp.Matrix([1,-b,v,w])
assert kernel_test == sp.Matrix([a-b**2,0,0,0])
assert border.subs({c:0,d:0,a:b**2}).rank()==1
old_degree = 4*3-5
assert old_degree + 2 == 9 < sp.binomial(3+2,2)
print("Marked-ray borders, seven old hyperplane degrees, and cubic deficit verified.")
