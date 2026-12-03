"""Intersection lattice and sharp equality conditions for projection from the contracted section."""
from fractions import Fraction

def pairing(a, b):
    e, f, *x = a
    g, h, *y = b
    return -3*e*g+e*h+f*g-sum(i*j for i,j in zip(x,y))

H=(2,7,*[-1]*8)
f=(0,1,*[0]*8)
E=(1,0,-1,*[0]*7)
K=(-2,-5,*[1]*8)
orth=tuple(j-Fraction(i,4) for i,j in zip(H,f))
assert pairing(H,H)==8 and pairing(H,E)==0 and pairing(E,E)==-4
assert pairing(orth,orth)==-Fraction(1,2)
assert tuple(k+h for k,h in zip(K,H))==tuple(2*j for j in f)
assert any(((-2*j).denominator!=1) for j in orth)
print("Degree bound four, multiplicity complement eight and Hodge equality obstruction checked.")
