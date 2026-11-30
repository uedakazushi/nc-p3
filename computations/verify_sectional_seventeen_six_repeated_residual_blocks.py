"""Check the three determinant blocks and the transverse nilpotent quotient."""
import sympy as sp

s,a,b,c,m,u,v,d,e,f = sp.symbols("s a b c m u v d e f")
border = sp.Matrix([[a,b,s],[b,c,0],[s,0,0]])
assert sp.expand(border.det() + s**2*c) == 0
base = sp.Matrix([[a,b,c],[b,d,e],[c,e,f]])
col = sp.Matrix([0,0,1])
update = s*base + m*col*col.T
assert sp.expand(update.det() - s**2*(s*base.det()+m*base.adjugate()[2,2])) == 0
moving = sp.Matrix([[s*a,s*b,v],[s*b,s*c,-u],[v,-u,m]])
assert sp.expand(moving.det()).coeff(s,1) == -a*u**2-2*b*u*v-c*v**2
for multiplicity in (2,3):
    n = multiplicity+1
    shift = sp.zeros(n+2)
    for i in range(n-1):
        shift[i+1,i] = 1
    assert (shift**multiplicity).rank() == 1
    assert shift**(multiplicity+1) == sp.zeros(n+2)
print("PASS: repeated-line determinant identities, moving-kernel obstruction and slice quotient")
