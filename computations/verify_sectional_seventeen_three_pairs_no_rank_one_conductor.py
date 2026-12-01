"""Verify gluing and the mixed tensor calculation over arbitrary coefficients."""
import sympy as sp

x, y, d, e = sp.symbols("x y d e")
r = x + 2*y + 3*d + 4*e
columns = sp.symbols("w0:16")
w = sp.Matrix(4,4,columns)*sp.Matrix([x,y,d,e])
b, c = sp.eye(4)[:,2], sp.eye(4)[:,3]
a1, a2 = sp.eye(4)[:,0], sp.eye(4)[:,1]
p = sp.Matrix([2,3,5,7])
q = p.dot(w)*w + e*(r*b+d*c)
assert q.subs(e,0) == (p.dot(w)*w).subs(e,0)
assert sp.simplify((q-p.dot(w)*w).subs(d,0) - (e*r*b).subs(d,0)) == sp.zeros(4,1)
assert a1.dot(q)*a2.dot(w) == a2.dot(q)*a1.dot(w)
old = sp.Matrix(sp.symbols("y0:4"))
mixed = a1.dot(w)*a2.dot(old)-a2.dot(w)*a1.dot(old)
assert sp.diff(mixed,old[1]) == a1.dot(w)
assert sp.diff(mixed,old[0]) == -a2.dot(w)
print("Verified two-plane gluing, projected fixed-column ratio and mixed tensor coefficients.")
