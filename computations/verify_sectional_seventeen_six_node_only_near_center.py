"""Check divisor identities and the off-line contraction alternatives in the remaining net."""
from itertools import combinations


def curve(degree, *multiplicities):
    return (degree, *multiplicities, *(0 for _ in range(8-len(multiplicities))))


def subtract(x, y):
    return tuple(a-b for a, b in zip(x,y))


def pair(x, y):
    return x[0]*y[0] - sum(a*b for a,b in zip(x[1:],y[1:]))


conic = curve(2, 1, 1, 1)
a = curve(1, 1, 1)
v1 = curve(1, 1, 0, 1)
v2 = curve(1, 0, 1, 1)
e = subtract(v2, a)
net = curve(2, 1, 0, 0, 0, 0, 0, 1, 1)
d = curve(2, 1, 1, 1, 1, 1, 1)
input_class = curve(5, 2, 2, 2, 1, 1, 1, 1, 1)
assert [pair(conic, c) for c in (v1, v2, e)] == [0, 0, 0]
assert pair(input_class, e) == 0 and pair(net, e) == 1
assert pair(net, d) == 3
for stationary_tip in (7, 8):
    centers = ('A','V1','V2',4,5,6,7,8)
    for four in combinations(centers,4):
        if len(set(four) & {4,5,6}) == 1:
            assert set(four) & {'A','V2',stationary_tip}
assert [20-2-13-exceptions for exceptions in (1,0)] == [4,5]
print("PASS: disjoint conic and late fibers, fixed exceptional degree, no off-line four-center line")

weights = [3, 2, 2, 2, 2, 1, 1, 1]
cubic_orders = [2, 1, 1, 1, 1, 1, 1, 1]
from itertools import chain

subsets = tuple(chain.from_iterable(combinations(range(8), size) for size in range(9)))
line_profiles = [s for s in subsets if len(s)==2 and sum(weights[i] for i in s)==5]
contracted = [s for s in subsets if sum(weights[i] for i in s)==6
              and sum(cubic_orders[i] for i in s)==3]
assert len(line_profiles) == len(contracted) == 4
assert all(0 in s for s in line_profiles)
assert all(len(s)==3 and all(weights[i]==2 for i in s) for s in contracted)
for u in line_profiles:
    for w in contracted:
        if set(u).intersection(w):
            assert set(u).intersection(w) == set(u)-{0}
print("PASS: two stationary-plane line profiles and their unique shared double center")
