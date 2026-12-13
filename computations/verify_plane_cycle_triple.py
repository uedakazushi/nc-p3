"""Weighted limits at a triple root. No coefficient sampling in graph bounds."""
from itertools import product
import sympy as sp


def bound(pencils):
    # In the dual kernel a monomial kills a vertex. A binomial identifies
    # two values up to a nonzero scalar. Ignore any extra cycle constraints.
    graph = {word:set() for word in map("".join,product("xyh",repeat=4))}
    killed = set()
    for i,pencil in enumerate(pencils):
        for relation in pencil:
            for suffix in map("".join,product("xyh",repeat=2)):
                pair = [s[-i:]+s[:-i] for s in (term+suffix for term in relation.split())]
                if len(pair)==1:
                    killed.add(pair[0])
                else:
                    u,v = pair
                    graph[u].add(v)
                    graph[v].add(u)
    surviving = 0
    while graph:
        todo = [next(iter(graph))]
        seen = set()
        while todo:
            u = todo.pop()
            if u not in seen:
                seen.add(u)
                todo.extend(graph.pop(u))
        surviving += int(not seen & killed)
    return surviving-17


def graphs():
    assert bound([("hy yh","hx xh")]*4)==9
    assert bound([("xx yh","hy xh"),("xx hy","yh hx")]*2)==8
    assert bound([("xx hh","hy yh")]*4)==8
    for i,j in product([False,True],repeat=2):
        pencils = [("xx hy" if flag else "xx","hy yh") for flag in (i,j)]
        assert bound(pencils+[("xx yh","hy"),("xx hy","yh")])<=8
    for flags in product([False,True],repeat=4):
        pencils = [("xx hy" if flag else "xx","hy yh") for flag in flags]
        if any(flags):
            assert bound(pencils)<=8
    print("PASS: 22 graph bounds")


def witness():
    # t=2, (p,q,r,w)=(2,3,6,4), h=0 in the four-nonzero chart.
    pairs = [(-2,-14),(-9,-4),(6,-12),(-10,0)]
    M = [sp.Matrix([[0,a],[b,1]]) for a,b in pairs]
    words = list(product(range(3),repeat=4))
    A = sp.zeros(81,72)
    for j,(i,d,x,y) in enumerate(product(range(4),range(2),range(3),range(3))):
        for a,b in product(range(3),repeat=2):
            if a==b==2:
                value = 2*i+d+1
            elif a==2:
                value = -M[i][d,b]
            elif b==2:
                value = -M[(i+1)%4][a,d]
            else:
                value = int(d==a==b==0)
            word = (a,b,x,y)
            A[words.index(word[-i:]+word[:-i]),j] = value
    assert A.to_DM().rank()==63
    print("PASS: rank 63 over Q")


if __name__=="__main__":
    graphs()
    witness()
