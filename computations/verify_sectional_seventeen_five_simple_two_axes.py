"""Bound distinct contraction values by testing disjoint marked curve classes."""
from fractions import Fraction


def partitions(remaining, least=1):
    if remaining == 0:
        yield ()
    for size in range(least, remaining+1):
        for tail in partitions(remaining-size, size):
            yield (size, *tail)


def upper_bound(lengths):
    """Only curves using whole chains can supply a value outside the chain values."""
    weight = [sum(length for j,length in enumerate(lengths) if mask & (1 << j))
              for mask in range(1 << len(lengths))]
    candidates = [(mask,a,b) for a,b,degree in ((1,0,1),(0,1,1),(1,1,2))
                  for mask,w in enumerate(weight) if w == 3*degree]
    neighbours = [0]*len(candidates)
    for i,(left,a,b) in enumerate(candidates):
        for j,(right,c,d) in enumerate(candidates[:i]):
            if weight[left & right] == a*d+b*c:
                neighbours[i] |= 1 << j
                neighbours[j] |= 1 << i

    best = 0

    def extend(available, size):
        nonlocal best
        best = max(best,size)
        while size + available.bit_count() > best:
            vertex = available.bit_length()-1
            available ^= 1 << vertex
            extend(available & neighbours[vertex],size+1)

    extend((1 << len(candidates))-1,0)
    return sum(length>=2 for length in lengths)+best


bounds = {}
for lengths in partitions(10):
    chains = sum(length>=2 for length in lengths)
    if chains >= 2:
        bounds[chains] = max(bounds.get(chains,0),upper_bound(lengths))
assert bounds == {2:6,3:7,4:7,5:7}
assert Fraction(-2)-Fraction((-2)**2,8) == -Fraction(5,2)
print("Maximum chain-plus-curve counts for each number of nontrivial chains:",bounds)
