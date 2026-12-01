"""Check the fixed double fibre and the common degree-two pencil, including satellite points."""

from itertools import product

from sympy import Matrix, symbols

# A relative-linear section with a double point at (t,z)=(0,0) has leading
# quadratic a*t**2+b*t*z. On the exceptional chart z=t*w its restriction is a+b*w.
a, b, t, z, w, w1, w2 = symbols("a b t z w w1 w2")
jet = a*t*t+b*t*z
line = (jet.subs(z, t*w)/t**2).expand()
assert line == a+b*w
assert Matrix([[1, w1], [1, w2]]).det() == w2-w1
assert Matrix([[1, w1], [0, 1]]).det() == 1
# More than cancellation of the leading jet is needed: once the fibre was removed,
# any residual section still of order >=2 has zero restriction to a degree-one fibre.

# Use additive Picard group coefficients with formal independent t_d, t_b, c.
# A=3*t_d in the four-centre case, and A=3*t_d+c-t_b in the two-pair case.
for hyperplane, other in [((3, 0, 0), (0, 1, 0)), ((3, -1, 1), (0, 0, 1))]:
    residual = tuple(h+b-d-c for h, b, d, c in zip(hyperplane, (0, 1, 0), (1, 0, 0), other))
    assert residual == (2, 0, 0)
print("Checked distinct and satellite direction constraints and both Picard group cancellations.")

# Strict exceptional coefficients after pulling back 2*C0+n*F_b
# in the four-point single chain, then subtracting the four simple conditions.
for n in range(8):
    first = 2+n-1
    second = first+n-1
    third = second-1
    fourth = third-1
    assert (min(first, second, third, fourth) >= 0) == (n >= 1)
for epsilon in (0, 1):
    assert 7-(2+1+epsilon) == 4-epsilon
    assert 8-2*(4-epsilon) == 2*epsilon


# At each new centre record the strict vertical curves passing through it.
# F is the old ruling on each local fibre. d and b refer to separate proper points.
def fibre(centres, fibre_coefficient):
    degrees = {'F':2}
    edges = {frozenset(('V','F'))}
    coefficients = {'F':fibre_coefficient}
    for i,(weight,passing,on_vertex) in enumerate(centres):
        coeff = sum(coefficients[p] for p in passing)+2*on_vertex-weight
        assert coeff >= 0
        coefficients[i]=coeff
        for p in passing:
            degrees[p]-=weight
        if on_vertex:
            passing=passing+['V']
        if len(passing)==2:
            edges.remove(frozenset(passing))
        edges.update(frozenset((i,p)) for p in passing)
        degrees[i]=weight
    assert min(degrees.values())>=0
    zeros={'V'}|{p for p,n in degrees.items() if n==0}
    classes=[{p} for p in zeros]
    for link in edges:
        if link<=zeros:
            meet=[c for c in classes if c&link]
            classes=[c for c in classes if not c&link]+[set.union(*meet)]
    positive=sum(coefficients[p]*n for p,n in degrees.items())
    return len(classes)-1,positive

# Local models for the fibre containing the section basepoint.
branch=[(1,['F'],1),(1,['F'],0)]
chain=[(1,['F'],1),(1,['F',0],0)]
for four,directions,other in product((False,True),('split','chain'),('none','split','chain','over_d','satellite')):
    if four != (other=='none'):continue
    bsites=branch if directions=='split' else chain
    if four:
        bsites=(branch+[(1,[0],0),(1,[1],0)] if directions=='split'
                else chain+[(1,[1],0),(1,[2],0)])
    bextra,bdegree=fibre(bsites, int(four)+int(directions=='split'))
    dsites=[(2,['F'],0)]
    mixed=other in ('over_d','satellite')
    if mixed:dsites.extend([(1,[0],0),(1,[0] if other=='over_d' else [0,1],0)])
    dextra,ddegree=fibre(dsites, 2+int(mixed))
    cextra=cdegree=0
    if other in ('split','chain'):
        csites=[(1,['F'],0),(1,['F'] if other=='split' else ['F',0],0)]
        cextra,cdegree=fibre(csites, 1)
    assert bdegree+cdegree+ddegree==2*int(directions=='split')
    assert 1+bextra+cextra+dextra == (1 if four else 2+int(other in ('chain','satellite')))
print('All local proximity graphs reproduce the fixed cycle degrees and nonfinite connected-fibre bounds.')
