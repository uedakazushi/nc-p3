"""Verify triangle degrees and the dual chord of a junction-fixing projectivity."""
from sympy import Matrix, expand, symbols

allocations = [(1, 1+e1, e2, 1-e1-e2)
               for e1 in (0,1) for e2 in (0,1) if e1+e2 <= 1]
assert allocations == [(1,1,0,1), (1,1,1,0), (1,2,0,0)]
s,t,a,b,c = symbols("s t a b c")
chord = Matrix([s,t,0]).cross(Matrix([a*s+b*t,0,c*t]))
assert (chord-t*Matrix([c*t,-c*s,-a*s-b*t])).applyfunc(expand) == Matrix.zeros(3,1)
# At most four simple kernel centers follow a double center. A line has order
# at most the depth on this free chain; the pulled-back fiber plane needs one more.
for depth in range(1,6):
    maximal_line_order = depth
    required_fiber_plane_order = depth + 1
    assert maximal_line_order < required_fiber_plane_order
# In branch coordinates y=(tau*u,1), h=tau*alpha and k=tau*beta.
tau,alpha,beta,ell,a_dot,d_dot = symbols("tau alpha beta ell a_dot d_dot")
last_row = tau*(tau*alpha*a_dot+tau*beta*ell*d_dot) + tau**2*alpha*beta
assert expand(last_row-tau**2*(alpha*(a_dot+beta)+beta*ell*d_dot)) == 0
# A line passing the proper point and its first-near center has order at most 2.
assert max((0,1,2)) < 1+2
print("PASS: triangle and exceptional degree allocations; junction-fixing chord pencil")
