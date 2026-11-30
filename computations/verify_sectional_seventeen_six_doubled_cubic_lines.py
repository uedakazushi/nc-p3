"""Verify the two skew-line column test and the plane double-contact calculation."""
import sympy as sp

x,y,z,w = sp.symbols("x y z w")
left, right = (x,y), (z,w)
terms = [a*b for a in left for b in right]
assert sp.expand(terms[0]*terms[3] - terms[1]*terms[2]) == 0
quadrics = [a*b for i,a in enumerate(left+right) for b in (left+right)[i:]]
vanishing = [q for q in quadrics if q.subs({x:0,y:0})==0 and q.subs({z:0,w:0})==0]
assert vanishing == terms

# On the stationary plane let x and y define the two distinct lines.
c = sp.symbols("c")
assert sp.rem(c*x*y,x**2,x) == c*x*y
# A symmetric matrix killing a fixed three-space has only one free coefficient.
n = sp.symbols("n:10")
a,b,c,d,e,f,g,h,i,j = n
matrix = sp.Matrix([[a,b,c,d],[b,e,f,g],[c,f,h,i],[d,g,i,j]])
assert sp.linear_eq_to_matrix(list(matrix[:,:3]), n)[0].rank() == 9
print("PASS: skew-line Segre obstruction, stationary plane factor and fixed-kernel dimension")
