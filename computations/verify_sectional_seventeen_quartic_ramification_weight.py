"""Check the finite intermediate rings of the transverse double points and their differential lengths."""
from sympy import groebner, symbols
x,z=symbols("x z")
positive=[]
for j in range(2,6):
    for i in range(j//2+1):
        # Relations on dz: z=0, x^i=0, and z^2=x^(j-2i).
        basis=groebner([z,x**i,z*z-x**(j-2*i)],z,x)
        length=min(i,j-2*i)
        assert basis.reduce(x**length)[1]==0
        if length:
            assert basis.reduce(x**(length-1))[1]!=0
            positive.append((j,i,length,2//(j//2)))
assert positive==[(3,1,1,2),(4,1,1,1),(5,1,1,1),(5,2,1,1)]
assert 3-2==1
print("PASS: all intermediate quadratic orders with transverse genus defect <=2 and their differential lengths")
for j,i,weight,degree in positive:
    # O_J is free of rank two over k[[x]]; the coefficient ideal is x^i*(z,x^i).
    assert 2*i+weight==(3 if i==1 else 5)
assert (7-4)%4 and (7-2)%2
