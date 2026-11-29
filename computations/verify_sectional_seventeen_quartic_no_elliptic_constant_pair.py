"""Check the degree budgets in the uniform elliptic exclusion and the triple-fiber algebra."""
from itertools import product
from sympy import Matrix, symbols, expand

# (plane degree, ruling degree; total transforms of the eight exceptional centers).
def meet(a,b):
    return a[0]*b[1]+a[1]*b[0]-sum(i*j for i,j in zip(a[2:],b[2:]))
D=(2,2,*([1]*8))
H=(7,5,3,3,3,3,3,3,2,2)
moving=tuple(i-2*j for i,j in zip(H,D))
assert (meet(H,H),meet(H,D),meet(D,D),meet(moving,moving))==(8,2,0,0)
budgets=[(h,d,s) for h,d,s in product(range(1,4),range(4),range(3))
         if h>=2*d and 8*s<=h*h and (s-d)%2==0]
assert [b for b in budgets if b[1]]==[(3,1,1)]
assert [m for m in range(1,10) if -3*m*m+17*m-14>=8]==[2,3]
assert -3*10+17<0
a,b,c,g,h,i,k=symbols("a b c g h i k")
u=Matrix([[0,c,k],[1,a,0],[0,b,0]])
v=Matrix([[0,k,i],[0,0,g],[1,0,h]])
s,t,r=b*g-k,b*h+c,g*a+i
assert (v*u-u*v-Matrix([[0,b*r-a*s,h*s-g*t],[0,s,-r],[0,t,-s]])).applyfunc(expand).is_zero_matrix
assert 3*4-3>4+4 and 10+4+4<20
print("PASS: nef low-degree obstruction, scroll-section genus, and the three associativity quadrics")
