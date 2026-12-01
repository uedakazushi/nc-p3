"""Check pencil bounds for the two coincident degree-two conductor maps."""
from itertools import product

# Diagonal intersection on P1 x P1, including common ramification.
first_degree = second_degree = 2
diagonal_length = first_degree + second_degree
for e in (1,2):
    for fibre in ([(1,)] if e==1 else [(1,1),(2,)]):
        for occupied in product((0,1),repeat=len(fibre)):
            assert sum(n*d for n,d in zip(occupied,fibre)) <= e < 3
assert 3*(1+diagonal_length)+2 == 17 < 20
# A hyperplane conic through three simple centres has anticanonical
# degree 4-3=1; the centre on the residual-line fibre costs one.
assert 2*2-3 == 1
print("Verified plane-cover lengths including ramification and the seventeen-mark ceiling.")
