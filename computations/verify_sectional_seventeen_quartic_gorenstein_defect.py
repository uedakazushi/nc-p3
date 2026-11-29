"""Exact second-jet and marked-point identities for the six-mark exclusion."""
import re
from pathlib import Path

from sympy import Matrix, expand, symbols

a, b, c, delta, eta, j, gamma, lam = symbols("a b c delta eta j gamma lam")
v = Matrix(symbols("v0 v1"))
R = Matrix([[a,b],[b,c]])
# Schur determinant with the fixed polar and the complement column on the mixed-null ray.
polar = j*delta*(lam*j*delta-gamma*eta)
column = j*v
block = R.row_join(column).col_join(column.T.row_join(Matrix([[polar]])))
assert expand(block.det()-R.det()*polar+j**2*(v.T*R.adjugate()*v)[0]) == 0
w = Matrix(symbols("w0 w1"))
adj = (w*w.T).adjugate()
assert expand((v.T*adj*v)[0]-(w[0]*v[1]-w[1]*v[0])**2)==0

# In coordinates B=s and C=c1*s+c2*z, elimination gives s=-c2*z*t/(1+c1*t).
# Higher terms of C do not affect the indicated first derivative of the residual.
s, z, t, c1, c2, a0, a1, a2 = symbols("s z t c1 c2 a0 a1 a2")
mixed_solution = -c2*z*t/(1+c1*t)
quadratic = a0*z*z+a1*z*s+a2*s*s
residual = ((quadratic-(c1*s+c2*z)*t*t).subs(s,mixed_solution)/z).cancel()
assert residual.diff(z).subs({z:0,t:0})==a0
assert (5-1)*(5-2)//2-4==2 and 7-2==5
print("PASS: null-direction Schur determinant, rank-one square, residual jet and quintic colength")

# Enumerate simultaneous plane-system centers without labeling identical points.
centers = [(m,n) for m in range(5) for n in range(4) if m+n and abs(m-n)<=1]
def profiles(index, input_budget, kernel_budget, mixed_budget):
    if input_budget == kernel_budget == mixed_budget == 0:
        yield ()
        return
    for pos in range(index, len(centers)):
        m, n = centers[pos]
        left = input_budget-m*m, kernel_budget-n*n, mixed_budget-m*n
        if min(left) >= 0:
            for tail in profiles(pos, *left):
                yield ((m,n),) + tail

actual = set()
excluded = []
for profile in profiles(0,17,12,13):
    genus = 6-sum(m*(m-1)//2 for m,n in profile)
    if genus <= 4:
        actual.add((genus,profile))
    else:
        excluded.append((genus,profile))
assert len(excluded)==1 and excluded[0][0]==5
# Read the typeset list itself; a swapped center or genus must fail the check.
paper = (Path(__file__).resolve().parents[1]/"sections/sectional_seventeen_quartic_gorenstein_defect.tex").read_text()
table = paper.split(r"g&\text{重複度型}")[1].split(r"\end{array}")[0]
listed = set()
for genus, row in re.findall(r"([0-4])&(.+?)\\\\",table,re.S):
    for pattern in row.split(";"):
        pairs = []
        for m,n,count in re.findall(r"(\d)(\d)(?:\^(\d+))?",pattern):
            pairs.extend([(int(m),int(n))]*int(count or "1"))
        listed.add((int(genus),tuple(sorted(pairs))))
assert listed==actual and len(actual)==11
print("PASS: all eleven genus-filtered quintic base profiles agree with the manuscript")
