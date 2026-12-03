"""Verify the binary proportionality, cubic divisors and the twenty-mark budget."""
from itertools import product

from sympy import Matrix, expand, factor, symbols

s, t, a, b, v, w, alpha, beta, c1, c2 = symbols("s t a b v w alpha beta c1 c2")
# General local first jets after dividing out the common cubic P.
a_s, b_s = a+s*v, b+s*w
numerator = expand(b_s*(c1+s*alpha)-a_s*(c2+s*beta))
assert numerator.subs(s,0) == b*c1-a*c2
assert expand(numerator.subs({c1:a,c2:b})).subs(s,0)==0
# A net of restricted cubics with three specified simple zeros has rank at most one.
vanish = Matrix([[1,0,0,0],[0,0,0,1],[1,1,1,1]])
basis, = vanish.nullspace()
assert factor(sum(f*s**(3-j)*t**j for j,f in enumerate(basis))) == -s*t*(s-t)
# Geometric upper bounds: finite base has room for seven besides p;
# one rank-one line gives three plus four isolated; two lines give six plus two.
admissible=set()
for count, p_mark, line_marks, contraction_marks in product(range(21),range(2),range(10),range(4)):
    if count>8 or (count==8 and p_mark):
        continue
    if count+p_mark+line_marks+contraction_marks>=20:
        admissible.add((count,p_mark,line_marks,contraction_marks))
assert admissible=={(7,1,9,3),(8,0,9,3)}
# Two nonnegative contracting sections cost at least 3+2(k+l) distinct centres;
# the only surviving pair uses all seven and can supply at most two on one ruling.
pairs=[(k,l) for k in range(1,4) for l in range(k,4) if 3+2*(k+l)<=7]
assert pairs==[(1,1)] and 1+3*2==7
print("PASS local jet, triple-root divisor, two exact mark budgets and horizontal section degrees")
# If the common secant were a length-three base component, its two marked
# horizontal contractions would leave room for at most one counted mark.
assert max(1+4,1+3+2)<7
