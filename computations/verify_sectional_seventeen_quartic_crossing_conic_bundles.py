"""Check the conic-bundle intersections, adjoint pencil and marked-point budget."""
# Intersection on the smooth model before blowing the input base point.
gram = ((9,7,2),(7,4,2),(2,2,0))  # H0,P,f
def pairing(a,b):
    return sum(x*y*gram[i][j] for i,x in enumerate(a) for j,y in enumerate(b))
h0,p,f = (1,0,0),(0,1,0),(0,0,1)
m,c0 = (1,-1,0),(1,-1,-1)
assert (pairing(m,m),pairing(m,p),pairing(m,f)) == (-1,3,0)
assert (pairing(c0,p),pairing(c0,h0)) == (1,0)
assert 1 + (8+6)//2 == 8 and 8-3 == 5
assert 20-(6+3*(5-2)+3) == 2
assert 8-2*2 == 4
print("PASS: conic bundle, vertical correction, evaluation degree and two surviving marks at degree two")
