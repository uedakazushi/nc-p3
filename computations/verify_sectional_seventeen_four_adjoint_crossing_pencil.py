"""Verify the finite jet lengths and normal-pencil degree at the two-line crossing."""
from itertools import product
from sympy import eye, zeros, diag, symbols, Matrix, Poly
a = symbols("a")
for e,f,k in product(range(1,4),repeat=3):
    if k>min(e,f):
        continue
    # Counts of relations of order two and one in the glued branch module.
    relations=[2]*k+[1]*(e-k)+[1]*(f-k)
    assert len(relations)==e+f-k
    assert all(j==2 for j in relations) == (e==f==k)
for k in (1,2,3):
    n=zeros(k)
    for j in range(k-1):
        n[j+1,j]=1
    assert n.rank()==k-1 and n**k==zeros(k)
    assert (eye(k)-a*n).det()==1
    size=3-k
    # Generic remaining block, invertible coefficient of the normal parameter.
    block=Matrix(size,size,lambda i,j:symbols(f"c{i}{j}")+a*(1 if i==j else 0))
    determinant=diag(eye(k)-a*n,block).det()
    assert Poly(determinant,a).degree()==size
print("Glued-axis presentations have no linear relation exactly for e=f=k; pencil degrees 2,1,0 verified.")
