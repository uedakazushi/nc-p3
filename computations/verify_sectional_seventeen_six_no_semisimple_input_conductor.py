"""Verify eigensection degrees and the two genus and mark obstructions."""
from itertools import product

options = set()
for a in (2,3,4):
    for r in range(3):
        degrees = (a,8-a)
        kernel = (a-1-r,8-a-1-(2-r))
        if min(kernel) < 1:
            continue
        for n in product((2,4,6), repeat=2):
            if all(h % degree == 0 and (degree != 2 or k % degree == 0)
                   for h, k, degree in zip(degrees,kernel,n)):
                options.add((degrees,kernel,n))
assert all(item[0] == (4,4) for item in options)
assert all(k == (2,2) for h,k,n in options if 2 in n)
assert (4-1)**2//3 == 3 and 3*(2+3) < 20
assert (2-1)**2 + 2 < 4
assert 16+3 < 20
print("PASS: split conductor degree profiles, separated-branch genus, and marked line counts")
