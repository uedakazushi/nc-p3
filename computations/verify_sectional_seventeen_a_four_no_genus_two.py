"""Verify section, flag and specialization budgets for the last A4 tacnode."""
from itertools import product
from sympy import Matrix, symbols, expand

# m<=3 and p>=m are necessary for a moving triple on a horizontal section.
admissible = set()
for d, alpha, centre, simple, kernel in product(range(2,6),range(2),range(2),range(2),range(3)):
    if centre+simple > 1:
        continue
    m = 2*d+1-alpha-centre-simple
    p = m-1+simple-kernel
    if m <= 3 and p >= m:
        admissible.add((d,alpha,centre,simple,kernel,m,p))
assert admissible == {(2,1,0,1,0,3,3)}
u,v = symbols("u v")
fixed = (u+v)*u**2
moving, beta = 2*u-v, v
for root, quotient in [(u,u*(u+v)),(u+v,u**2)]:
    assert expand(fixed*beta*moving - quotient*root*beta*moving) == 0
# Independent quadrics on a line <e0,e1> and a point e2.
X,Y,Z,W=symbols("X Y Z W")
restrictions=[]
for i, left in enumerate((X,Y,Z,W)):
    for right in (X,Y,Z,W)[i:]:
        form = left*right
        on_line = form.subs({X:u,Y:v,Z:0,W:0})
        at_point = form.subs({X:0,Y:0,Z:1,W:0})
        restrictions.append([on_line.coeff(u,2),on_line.coeff(u,1).coeff(v,1),
                             on_line.coeff(v,2),at_point])
assert Matrix(restrictions).rank() == 4
assert 20-3-3-2 > 12-2
assert 20-3-3-3-1 > 12-2-1
assert 20-3-2 > 16-3
assert 20-3-3-1+3+1 > 16
print("Unique moving triple profile, conductor-plus-pinned incidence and both degree obstructions verified.")

# Standard cubic marking. A contracted neighbour is invisible to J and M.
def dot(x,y):
    return x[0]*y[0]-sum(a*b for a,b in zip(x[1:],y[1:]))
J=(4,-2,-1,-1,-1,0,0)
M=(1,-1,0,0,0,0,0)
inverse=(0,0,0,0,0,1,-1)
from runpy import run_path
from pathlib import Path
roots=run_path(str(Path(__file__).with_name("verify_sectional_seventeen_a_two_split_centre.py")))["roots"]
assert dot(inverse,inverse)==-2 and dot(J,inverse)==dot(M,inverse)==0
assert any(dot(J,t)==2 and dot(M,t)==1 and dot(t,inverse)==1 and
           any(dot(j,J)==dot(j,M)==dot(j,inverse)==0 and dot(j,t)==1 for j in roots)
           for t in roots)
