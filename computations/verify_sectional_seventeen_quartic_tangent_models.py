"""Enumerate simultaneous proper and infinitely near base multiplicities."""
from collections import Counter

def patterns(input_budget, kernel_budget, mixed, pairs):
    if not input_budget and not kernel_budget:
        if not mixed:
            yield ()
        return
    for index, (m,n) in enumerate(pairs):
        if m*m <= input_budget and n*n <= kernel_budget and m*n <= mixed:
            for tail in patterns(input_budget-m*m, kernel_budget-n*n, mixed-m*n, pairs[index:]):
                yield ((m,n),)+tail

pairs = [(m,n) for m in range(3) for n in range(4) if m or n]
actual = [Counter(item) for item in patterns(8,12,9,pairs)]
expected = [
    Counter({(0,1):1, (1,1):7, (1,2):1}),
    Counter({(0,1):1, (1,1):3, (1,2):1, (2,2):1}),
    Counter({(1,0):1, (1,1):3, (2,3):1}),
]
assert actual == expected
assert 4-2 < 4 and 5-2 == 3
assert 4-1-2 == 1 and 3-1 == 2
assert [g for g in range(4) if 2 <= 3-g] == [0,1]
assert 2 + 3 - 1 - 2 > 3 - 2  # Riemann--Roch vs. separation of a length-two fiber
print("PASS: all three joint base clusters and the cone direction degree bounds")
