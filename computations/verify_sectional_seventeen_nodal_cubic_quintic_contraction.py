"""Check the quintic contraction lattice, conductor alternatives and quadric data."""


def pairing(a, b):
    return a[0]*b[0] - sum(x*y for x, y in zip(a[1:], b[1:]))


P = (3,1,1,1,1,1,1)
J = (4,2,1,1,1,0,0)
M = (1,1,0,0,0,0,0)
B = tuple(j-p-m for j,p,m in zip(J,P,M))
assert (pairing(B,B),pairing(B,P),pairing(B,J),pairing(B,M)) == (-2,2,0,0)
contractions = {frozenset(),frozenset({1}),frozenset({2}),frozenset({1,2})}
for m,n in [(2,2),(2,3)]:
    data = set()
    for first in contractions:
        for second in contractions:
            if (len(first),len(second)) != (m-1,n-1):
                continue
            k = len(first & second)
            # Q=2M+T1+T2-P5, using M.T_i=1 and M.P5=2.
            square = (m-3)+(n-3)+5+8-8+2*k-2*(m+n-2)
            degree = 4+(m+n-2)-5
            data.add((k,square,degree))
    assert data == ({(0,-1,1),(1,1,1)} if n==2 else {(1,0,2)})
# Coordinates on a marked smooth quadric: two ruling degrees and total exceptional coefficients.
def quad(a,b):
    return a[0]*b[1]+a[1]*b[0]-sum(i*j for i,j in zip(a[2:],b[2:]))
kernel = (2,2,1,1,1,1,1,0)
input_bundle = (3,3,2,2,1,0,0,1)
conic = (1,1,1,1,0,0,0,0)
assert (quad(kernel,kernel),quad(input_bundle,input_bundle),quad(input_bundle,kernel))==(3,8,7)
assert (quad(conic,kernel),quad(conic,input_bundle),quad(conic,conic))==(2,2,0)
print("Quintic fixed contraction, conductor squares and simultaneous quadric model verified.")
