"""Check the quantum flag diagrams over a rational field with six independent parameters."""
from itertools import combinations, product

from sympy import cancel, prod, symbols

pairs = tuple(combinations(range(4),2))
parameters = dict(zip(pairs,symbols("q01 q02 q03 q12 q13 q23")))
def q(i,j):
    if i==j:
        return 1
    return parameters[i,j] if i<j else 1/parameters[j,i]

def left_factor(i,exponents):
    return prod(q(j,i)**exponents[j] for j in range(i))

def add_letter(i,exponents):
    return tuple(n+int(j==i) for j,n in enumerate(exponents))

for i,j in product(range(4),repeat=2):
    for monomial in [(0,0,0,0),(1,2,1,3)]:
        first = left_factor(j,monomial)*left_factor(i,add_letter(j,monomial))
        second = left_factor(i,monomial)*left_factor(j,add_letter(i,monomial))
        assert cancel(q(i,j)*first-second)==0
lambdas=symbols("l0:4", nonzero=True)
for j in range(4):
    monomial=(1,0,2,1)
    twist=prod(x**(-n) for x,n in zip(lambdas,monomial))
    twist_after=prod(x**(-n) for x,n in zip(lambdas,add_letter(j,monomial)))
    assert cancel(lambdas[j]*twist_after-twist)==0
for width in (2,3,4):
    for i in range(4):
        assert 3 in set(range(4-width,4)) & set(range(i,4))
print("PASS normal flag squares, diagonal twist compatibility and the surviving coordinate")
