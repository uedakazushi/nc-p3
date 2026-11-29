"""Check the square completion and the direction-quadric inverse in polynomial coordinates."""
from sympy import expand, symbols
d,u,ell,linear,quad,lam,v = symbols("d u ell linear quad lam v")
N=u*ell+d*linear
assert expand(N**2-d**2*(linear**2-quad) -
              (u**2*ell**2+2*d*u*ell*linear+d**2*quad)) == 0
# With d=u*ell/(v-linear), the numerator after clearing the denominator is u*ell*v.
assert expand(u*ell*(v-linear)+u*ell*linear-u*ell*v) == 0
assert 4-(7-1)//2 == 1
print("PASS: vertical double fiber square completion, inverse projection and defect-three budget")
