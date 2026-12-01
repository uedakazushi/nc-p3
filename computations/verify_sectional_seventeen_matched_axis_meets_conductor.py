"""Divided differences for quadratic entries and binary square detection on a skew axis."""
import sympy as sp

x = sp.Matrix(sp.symbols('x:3'))
direction = sp.Matrix(sp.symbols('v:3'))
a, b = sp.symbols('a b')
coords = sp.symbols('c:10')
quadratic = coords[0] + sum(coords[i+1]*x[i] for i in range(3))
quadratic += sum(c*x[i]*x[j] for c, (i,j) in zip(coords[4:], ((0,0),(0,1),(0,2),(1,1),(1,2),(2,2))))
line = lambda t: quadratic.subs(dict(zip(x, x+t*direction)), simultaneous=True)
divided = sp.cancel((line(a)-line(b))/(a-b))
assert sp.expand(divided.subs({a:0,b:0})-sp.Matrix([quadratic]).jacobian(x).dot(direction)) == 0
A,B,C = sp.symbols('A B C')
r,s,t,u = sp.symbols('r s t u')
form = sp.Matrix([[A,B],[B,C]])
change = sp.Matrix([[r,s],[t,u]])
assert sp.expand((change.T*form*change).det()-change.det()**2*form.det()) == 0
print('Quadratic divided difference and skew-axis binary square test verified.')
