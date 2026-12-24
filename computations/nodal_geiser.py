"""Configurations of unoriented orthogonal roots on the degree-two surface.

Coordinates are in the basis h,e_1,...,e_7. A root is oriented by the
first nonzero coordinate. Independent reflections change these orientations.
"""
from collections import deque
from itertools import combinations, permutations
from functools import lru_cache


H = (3,)+(-1,)*7
h = (1,)+(0,)*7


def dot(u,v):
    return u[0]*v[0]-sum(a*b for a,b in zip(u[1:],v[1:]))


def orient(v):
    return v if next(i for i in v if i)>0 else tuple(-x for x in v)


def roots():
    result = []
    for i,j in combinations(range(1,8),2):
        result.append(tuple(int(k==i)-int(k==j) for k in range(8)))
    for n in (3,6):
        for group in combinations(range(1,8),n):
            result.append((n//3,)+tuple(-int(i in group) for i in range(1,8)))
    return tuple(result)


ROOTS = roots()


def reflect(x,g):
    m = dot(x,g)
    return tuple(a+m*b for a,b in zip(x,g))


def blowdowns():
    """The 576 unoriented-by-order exceptional bases, encoded by the line."""
    low = [(1,[0]*7), (2,[1]*3+[0]*4), (3,[2,1,1,1,1,0,0]),
           (4,[3]+[1]*6), (4,[2,2,2,1,1,1,0])]
    for degree,row in low:
        for m in sorted(set(permutations(row))):
            yield (degree,)+tuple(-b for b in m)
            yield (9-degree,)+tuple(b-3 for b in m)


LINES = tuple(blowdowns())


def letter_actions():
    index = {x:i for i,x in enumerate(ROOTS)}
    for g in (ROOTS[0],ROOTS[6],ROOTS[11],ROOTS[15],ROOTS[18],ROOTS[20],ROOTS[21]):
        yield tuple(index[orient(reflect(x,g))] for x in ROOTS)


def orbit(item,actions):
    """Orbit of a sorted tuple of root indices under the simple reflections."""
    seen = {item}
    pending = deque([item])
    while pending:
        cur = pending.popleft()
        for action in actions:
            nxt = tuple(sorted(action[i] for i in cur))
            if nxt not in seen:
                seen.add(nxt)
                pending.append(nxt)
    return seen


def frames(maximum=6):
    """All orthogonal subsets by one-letter extension, keeping disjoint orbits."""
    actions = tuple(letter_actions())
    perp = [{j for j,y in enumerate(ROOTS) if dot(x,y)==0} for x in ROOTS]
    current = {()}
    for size in range(maximum+1):
        remaining = current.copy()
        while remaining:
            u = min(remaining)
            block = orbit(u,actions)
            assert block <= remaining
            remaining.difference_update(block)
            yield tuple(ROOTS[i] for i in u),len(block)
        if size==maximum:
            break
        current = {u+(j,) for u in current for j in range(u[-1]+1 if u else 0,len(ROOTS))
                   if all(j in perp[i] for i in u)}


def fixed_lines(frame):
    """Index triples giving (H-D_i-D_j-D_k)/2 in the integral lattice."""
    return [I for I in combinations(range(len(frame)),3)
            if all((x-sum(frame[i][k] for i in I))%2==0 for k,x in enumerate(H))]


def admissible(frame):
    return [v for v in LINES if all(dot(v,g)==1 for g in frame)]


def deck(line,frame):
    """Only called on admissible lines."""
    return tuple(3*a-b-sum(v[i] for v in frame) for i,(a,b) in enumerate(zip(H,line)))


@lru_cache(maxsize=1)
def enumeration():
    """Number before taking projective automorphisms of the quartic."""
    data = {}
    for frame,size in frames():
        key = len(frame),len(fixed_lines(frame))
        assert key not in data
        subset = set(admissible(frame))
        assert len(subset)%2==0
        for x in subset:
            y = deck(x,frame)
            assert x!=y and y in subset and deck(y,frame)==x
        data[key] = size,len(subset)//2
    return data
