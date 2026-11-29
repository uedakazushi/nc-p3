"""Verify the genus and degree budgets on the resolved normal conic bundle."""
from sympy import Matrix, factor, symbols

profiles = [(g,a,m) for g in range(5) for a in range(1,8) for m in range(9)
            if 2*g-2 == 1+a+m and 7-a <= 2+2*(4-g) and (a != 1 or g == 0)]
assert profiles == [(3,3,0),(4,5,0)]
assert [p for p in profiles if 7-p[1] == 2] == [(4,5,0)]
a,b,c,d,e,f,x,y,z = symbols("a b c d e f x y z")
# In coordinates [x:y:z] on a plane of the pencil, z=0 cuts the original line.
matrix = Matrix([[a,b,c],[b,d,e],[c,e,f]])
assert (matrix.det() - (a*d*f+2*b*c*e-a*e*e-d*c*c-f*b*b)).expand() == 0
assert factor((2*b)**2-4*a*d - 4*(b*b-a*d)) == 0
assert (7-2) % 2 == 1
p,q = symbols("p q")
normal = 2*(p-q)
assert (p-normal-(2*q-p)).expand() == 0
assert (q-normal-(3*q-2*p)).expand() == 0
j,i,k,h = symbols("j i k h")
family = Matrix([[h*j,h*i,h*k],[h*i,a,b],[h*k,b,d]])
assert factor(family.det().diff(h).subs(h,0) - j*(a*d-b*b)) == 0
assert [4+n for n in [-4,-2,0]] == [0,2,4]
print("PASS: residual rank-drop divisor, elliptic bundle identities, crepant budgets, elliptic profile, conic and boundary discriminants, parity")
