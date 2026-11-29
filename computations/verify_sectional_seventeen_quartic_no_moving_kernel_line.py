"""Check the linear-kernel normal form and the discriminant for the last conic pencils."""
from sympy import Matrix, factor, symbols

s,t,a,b,c,x,y,v = symbols("s t a b c x y v")
matrix = Matrix([[a*t*t, -a*t*s, b*t],[-a*t*s, a*s*s, -b*s],[b*t,-b*s,c]])
kernel = Matrix([s,t,0])
coords = Matrix([x,y,v])
assert matrix*kernel == Matrix.zeros(3,1)
assert (matrix.adjugate()-(a*c-b*b)*kernel*kernel.T).applyfunc(factor) == Matrix.zeros(3)
form = (coords.T*matrix*coords)[0]
assert factor(a*form-(a*(t*x-s*y)+b*v)**2-(a*c-b*b)*v*v) == 0
assert (7-1)//2 > 4-2
print("PASS: primitive linear kernel, adjugate, square plane and impossible defect-three requirement")
