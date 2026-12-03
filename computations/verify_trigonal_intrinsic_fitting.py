"""Exact checks of finite monogenic Fitting ideals and the jet boundary via residues."""
from itertools import combinations
from sympy import Matrix, Poly, expand, prod, symbols

# Dependency on a nonreduced base: work modulo (x,y)^3, where the three
# independent quadratic generators survive.
x,y,t,s=symbols("x y t s")
relation=Matrix([[x,0,0],[y,x,0],[0,y,x]])
last={expand(relation[[1,2],cs].det()) for cs in combinations(range(3),2)}
all_minors={expand(relation[rs,cs].det())
            for rs in combinations(range(3),2) for cs in combinations(range(3),2)}
assert last=={x*x,x*y,y*y} and all_minors==last|{0}

# Alternants for the nonconsecutive coordinate rows use the *same*
# Vandermonde as the last rows. Check a genuinely nonlinear quotient.
T=symbols("T0:3")
degrees=(0,2,4)
alternant=Matrix([[v**deg for v in T] for deg in degrees]).det()
vandermonde=prod(T[j]-T[i] for i,j in combinations(range(3),2))
assert expand(alternant-vandermonde*prod(T[i]+T[j] for i,j in combinations(range(3),2)))==0
# On an arbitrary monic algebra, the first r top-coefficient translates
# form a unimodular triangular change from the last r coordinate rows.
for d in (2,3,4,5):
    f=Poly(t**d+2*t**(d-1)-3*t+1,t)
    rows=Matrix(d,d,lambda i,j: Poly(t**(i+j),t).rem(f).nth(d-1))
    for r in range(1,d+1):
        assert rows[:r,:d-r]==Matrix.zeros(r,d-r)
        assert abs(rows[:r,d-r:].det())==1

# Connecting homomorphism: pair s^(a-e) times a Taylor polynomial with ds.
for order in (1,2,3):
    coeffs=symbols(f"c0:{order}")
    jet=sum(c*s**i for i,c in enumerate(coeffs))
    for a in range(order):
        assert expand(s**(a-order)*jet).coeff(s,-1)==coeffs[order-1-a]
print("PASS nilpotent-base minors, universal alternant example, monic triangular bases and residue jet rows")

# Expand the extra Koszul column in a local elementary presentation.
l,m=symbols("l m")
upper=Matrix([[1,t,x,0],[0,1,y,t],[t,0,1,x]])
p=Matrix([[2,3,t,x]])
q=Matrix([[y,t,2,1]])
top=upper.row_join(Matrix.zeros(3,1))
presentation=top.col_join(p.row_join(Matrix([-m]))).col_join(q.row_join(Matrix([l])))
assert expand(presentation.det() - upper.col_join(l*p+m*q).det())==0
for rho in range(3):
    upper=Matrix.zeros(3,4)
    upper[0,0]=1
    extra=Matrix.zeros(2,4)
    for j in range(rho):
        extra[j,1+j]=1
    assert 5-upper.col_join(extra).rank()==4-rho
print("PASS five-generator conic comparison and all three marked fibre lengths")

# Compare the moving comparison line and the fat section as scheme ideals,
# including the doubled/tripled evaluation parameter.
from sympy import groebner
a,b,k,q=symbols("a b k q")
for order in (2,3):
    union=groebner([q*k,q*a,q*s,(1-q)*k,(1-q)*a,(1-q)*b,(1-q)*s**order],
                   q,k,a,b,s,order="lex")
    eliminated=[p.as_expr() for p in union.polys if not p.as_expr().has(q)]
    assert groebner(eliminated,k,a,b,s,order="lex")==groebner(
        [k,a,s*b,s**order],k,a,b,s,order="lex")
print("PASS exact conic comparison line and fat-section union at the repeated Smith point")
