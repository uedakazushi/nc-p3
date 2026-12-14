"""Independent contractions of divergence-free logarithmic brackets in characteristic zero.

The two lists at a vertex specify the destinations of the first and second
skew slots respectively. Both inputs at each destination are symmetric.
"""
from itertools import product
from functools import lru_cache
from sympy import Matrix

FAMILIES = {
    4: [('1032','2301'), ('1032','2310')],
    6: [('341052','453120'), ('504231','251403'), ('435102','350421')],
    8: [('65041273','23416705'), ('54361270','20576431'),
        ('45613072','37056214'), ('53426710','12753046')],
    9: [('608472135','563710824')],
    11:[('6a193802754','3261075a489')]
}
TESTS = [(1,2,4),(1,3,5),(2,4,7),(2,3,8),(4,2,3),(5,6,8),(7,4,2)]


def skew(a,b,c):
    return ((0,a,b,-a-b),(-a,0,c,a-c),(-b,-c,0,b+c),(a+b,c-a,-b-c,0))


@lru_cache(None)
def color_sum(edges,Q):
    # A color is the common letter on a cycle of delta identifications.
    size = 1+max(max(e) for e in edges)
    def color(labels,v):
        if len(labels)==size:
            return v
        ans = 0
        for j in range(4):
            y = v
            for a,b in edges:
                if b==len(labels):
                    y *= Q[labels[a]][j]
                    if not y:
                        break
            if y:
                ans += color(labels+[j],y)
        return ans
    return color([],1)


def evaluate(n,pair,Q):
    f,g = [[int(c,16) for c in w] for w in pair]
    assert sorted(f)==sorted(g)==list(range(n))
    dest = [2*j+b for t in zip(f,g) for b,j in enumerate(t)]
    ans = 0
    for flips in product(range(2),repeat=n):
        labels = [-1]*(2*n)
        count = 0
        for i in range(2*n):
            if labels[i]!=-1:
                continue
            j = i
            while labels[j]==-1:
                labels[j] = count
                j = dest[j]^flips[dest[j]//2]
            count += 1
        edges = list(zip(labels[::2],labels[1::2]))
        if any(i==j for i,j in edges):
            continue
        sign = (-1)**sum(i>j for i,j in edges)
        edges = tuple(sorted((min(i,j),max(i,j)) for i,j in edges))
        ans += sign*color_sum(edges,Q)
    return ans


if __name__=='__main__':
    for n,pairs in FAMILIES.items():
        ar = Matrix([[evaluate(n,pair,skew(*args)) for args in TESTS] for pair in pairs])
        pivots = ar.rref()[1]
        assert len(pivots)==len(pairs), (n,ar)
        print('PASS',n,pivots,ar[:,list(pivots)].det())
