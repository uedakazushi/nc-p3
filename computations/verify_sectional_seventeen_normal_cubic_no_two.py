"""Check the depleted quartic cone budget for the contracted-end model."""
from itertools import product

# Classes are (a,b) for a*H+b*f on F2, where H^2=2, H.f=1, f^2=0.
def intersection(left, right):
    a, b = left
    c, d = right
    return 2*a*c+a*d+b*c

vertex = (1, -2)
residual = (1, 2)
assert intersection(vertex, vertex) == -2
assert intersection(residual, (0, 1)) == 1
upper = []
for delta in range(5):  # gcd of the two coefficients divides the nonzero vertex quartic
    horizontal = (1, 4-delta)
    degree = intersection(residual, horizontal)
    assert degree == 8-delta
    for h in range(delta+1):
        for j in range(h+1):
            for k in range(min(2, j)+1):
                count = degree-j+3*k+h-j
                assert count <= 8+k <= 10
                upper.append(count)
assert max(upper) == 10
lower = [20-conductor-defect-contractions
         for conductor, defect, contractions in product(range(4), range(4), range(3))]
assert min(lower) == 12
print("Quartic residual intersection budget <= 10; required external marks >= 12.")
