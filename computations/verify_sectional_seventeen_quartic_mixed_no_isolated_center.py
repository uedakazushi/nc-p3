"""Enumerate every low-degree moving pencil class in the two isolated-center lattices."""
from itertools import combinations_with_replacement, product

for k in (6,7):
    heavy = 2*k-8
    assert 3*heavy + 2*(8-heavy) == 8+2*k
    assert 9*heavy + 4*(8-heavy) == 10*k-8
    candidates = []
    for a,b in product(range(2*k*3//8+1),range(2*5*3//8+1)):
        counts = range(min(a,b)+1)
        for hi,lo in product(combinations_with_replacement(counts,heavy),
                             combinations_with_replacement(counts,8-heavy)):
            u = hi+lo
            h = 5*a+k*b-3*sum(hi)-2*sum(lo)
            square = 2*a*b - sum(x*x for x in u)
            anti = 2*a+2*b-sum(u)
            if 1<=h<=3 and 0<=8*square<=h*h and 0<=anti<=square+2 and (square-anti)%2==0:
                candidates.append((a,b,u,h))
    assert candidates==[(2,2,(1,)*8,2)]
print("PASS: both eight-center lattices have only the anticanonical low-pencil candidate")
