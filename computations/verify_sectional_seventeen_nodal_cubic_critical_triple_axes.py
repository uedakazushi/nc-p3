"""Evaluate the three fibre points and the two-ruling base-component obstruction."""
from sympy import Matrix
from itertools import product

# Two distinct points of K and a third point are independent exactly off K.
first=Matrix([1,0,0,0])
second=Matrix([0,1,0,0])
for third in product(range(2),repeat=4):
    assert (Matrix.hstack(first,second,Matrix(third)).rank()==3) == any(third[2:])
# With f=(1,0), g=(0,1), remove two f rulings and test g through the other double point.
def intersection(left,right):
    return left[0]*right[1]+left[1]*right[0]
assert intersection((1,3),(0,1))==1 < 2
assert all(d+2-n3 >= 2 for d in range(1,4) for n3 in (0,1))
assert [m for m in (1,2,3) if m+2<=3]==[1]
print("Independent kernel fibres, the opposite fixed ruling and the exceptional length budget verified.")
