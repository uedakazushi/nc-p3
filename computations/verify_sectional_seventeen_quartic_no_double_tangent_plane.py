"""Verify the two-center double-cover adjunction and the vertical pencil calculation."""
# Pullbacks on the plane blown up at u,v.
def plane(a, b):
    return a[0]*b[0] - a[1]*b[1] - a[2]*b[2]
a = (2,-1,-1)
ky = (-3,1,1)
t0 = (1,-1,-1)
f0 = (1,0,-1)
assert plane(a,a) == 2 and plane(a,ky) == -4
assert plane(a,t0) == plane(f0,t0) == 0 and plane(t0,t0) == -1
assert 1 + (plane(a,a) + plane(a,ky))//2 == 0

# Basis H,P,L,T,f on the normal double cover. T is one sheet over the strict line.
gram = ((8,7,6,1,2), (7,4,4,0,2), (6,4,2,1,2), (1,0,1,-1,0), (2,2,2,0,0))
n = (1,-1,0,1,0)
degrees = tuple(sum(v*c for v,c in zip(row,n)) for row in gram)
assert degrees == (2,3,3,0,0)
n_square = sum(c*d for c,d in zip(n,degrees))
assert n_square == -1
assert 1 + (n_square+degrees[2])//2 == 2
assert 1 + (gram[0][0]-gram[0][2])//2 == 2
assert degrees[0] - gram[0][4] == 0
print("PASS: branch and strict-line intersections, genus two, vertical divisor and degree zero restriction")
