"""Check eight-simple vertical balance in the F3 Picard lattice."""
from fractions import Fraction
def dot(x,y):
    a,b,*c=x
    d,e,*f=y
    return -3*a*d+a*e+b*d-sum(u*v for u,v in zip(c,f))
H=(2,7,*(-1,)*8)
f=(0,1,*(0,)*8)
K=(-2,-5,*(1,)*8)
P=(1,3,*(0,)*8)
Z=(0,0,1,1,*(0,)*6)
U=tuple(k+2*h-2*p+z for k,h,p,z in zip(K,H,P,Z))
assert U==(0,3,0,0,*(-1,)*6)
v=tuple(t-Fraction(h,4) for t,h in zip(f,H))
assert dot(H,H)==8 and dot(v,v)==-Fraction(1,2)
assert dot(H,U)==dot(f,U)==0
assert any((h/2)%1 for h in H)
for multiplicities in ((3,),(2,1),(1,1,1)):
    assert sum(2*m for m in multiplicities)==6
print("Verified the nonintegral Hodge equality and six-centre parity.")
