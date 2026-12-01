"""Normal discriminant test on the two-centre double conductor, over the rationals."""
import sympy as sp

t = sp.symbols("t")
M = sp.diag(1-t, t, t*(1-t))
J = sp.Matrix([[1+2*t, 1-t], [3*t, t], [2*t, 4*t]])
P = sp.Matrix([[1, 2], [2, 1]])
C = M.row_join(J).col_join(J.T.row_join(P))
H = (M.det()*P - J.T*M.adjugate()*J).applyfunc(sp.factor)
assert sp.expand(H.det()-M.det()*C.det()) == 0
assert sp.factor(M.det()) == t**2*(t-1)**2
assert H.applyfunc(lambda h: sp.cancel(h/t**2).subs(t, 0)) == sp.Matrix([[0,1],[1,0]])
R = sp.Poly(sp.cancel(C.det()/t**2),t)
assert R.degree() == 4 and R.gcd(R.diff()).degree() == 0
print("Bordered determinant identity and a failed two-mark jet:", R.as_expr())
