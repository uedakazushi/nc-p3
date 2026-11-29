"""Check the rational scroll conductor, two-center bounds and horizontal alternatives."""
import sympy as sp
P = sp.Matrix([1,0])
f = sp.Matrix([0,1])
I = sp.Matrix([[4,1],[1,0]])
def meet(a,b):
    return (a.T*I*b)[0]
D = 2*P-2*f
assert (meet(P,D),meet(f,D),meet(D,D))==(6,2,8)
assert [(a,b) for a in range(3) for b in range(3) if a+b==4]==[(2,2)]
for image_degree in (1,2):
    assert (2*image_degree+3-2)%2==1
assert (3+3-2)%3!=0
assert [(a,4-a,(a-1)*(3-a)) for a in (1,2)]==[(1,3,0),(2,2,1)]
print("PASS: anticanonical conductor degree, two-center multiplicities and scroll degree congruences")
