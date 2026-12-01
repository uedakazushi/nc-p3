"""Check the weak cubic polarizations and the marked-fibre count."""
from itertools import combinations


def pairing(a, b):
    return a[0] * b[0] - sum(x * y for x, y in zip(a[1:], b[1:]))


P = (3, 1, 1, 1, 1, 1, 1)
five = (5, 2, 2, 1, 1, 1, 1)
double = (6, 2, 2, 2, 2, 2, 1)
lines = [(2, 0, 1, 1, 1, 1, 1), (2, 1, 0, 1, 1, 1, 1)]
assert tuple(3*p-j for p,j in zip(P, five)) == tuple(map(sum, zip(*lines)))
assert pairing(*lines) == 0
assert all(pairing(P, l) == 1 and pairing(l, l) == -1 for l in lines)
line = tuple(j-2*p for j,p in zip(double, P))
assert (pairing(P,line), pairing(line,line), pairing(double,line)) == (1,-1,1)
all_lines = [tuple([0]+[-int(j == i) for j in range(6)]) for i in range(6)]
all_lines += [tuple([1]+[int(j in indices) for j in range(6)])
              for indices in combinations(range(6), 2)]
all_lines += [tuple([2]+[int(j != i) for j in range(6)]) for i in range(6)]
transversals = [t for t in all_lines if all(pairing(t,l) == 1 for l in lines)]
assert len(transversals) == 5
assert all(pairing(a,b) == 0 for a,b in combinations(transversals, 2))
assert tuple(map(sum,zip(*transversals))) == tuple(3*p-2*(a+b) for p,a,b in zip(P,*lines))
# Relative rank-two incidence counts on the two families of pointed curves.
for base, simple_count, curve_dim, choices in [(12,5,10,5), (12,4,9,4)]:
    n = base+2*simple_count
    assert base+curve_dim+choices-3 == n+2
    assert n+2+5 < n+6+8-6
for length, expected in [(10,[10,8,5]),(11,[9,7,4])]:
    assert [20-3*r-(length-int(r>0)) for r in range(3)] == expected
print("Weak cubic genus-four polarization, incidence dimensions and six mark bounds PASS")
