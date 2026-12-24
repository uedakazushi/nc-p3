"""Two finite enumerations for the nodal Geiser theorem.

Count incidences first with the root frame fixed and then with the
blowdown fixed. The second search uses triples of a seven-element set.
"""
from collections import Counter
from itertools import combinations

from nodal_geiser import (H, ROOTS, LINES, dot, enumeration, h, orient, reflect)


def triple_counts():
    points = range(7)
    triples = list(map(frozenset,combinations(points,3)))
    results = Counter()

    def extend(family,remaining):
        indices = Counter(i for t in family for i in t)
        node_lines = sum(n==3 for n in indices.values())
        results[len(family),node_lines] += 1
        if len(family)==6:
            return
        for i,s in enumerate(remaining):
            extend(family+[s],[t for t in remaining[i+1:] if len(t&s)==1])
    extend([],triples)
    return results


def verify():
    assert len(set(ROOTS))==63 and len(set(LINES))==576
    assert all(dot(x,x)==-2 and dot(x,H)==0 for x in ROOTS)
    assert all(dot(z,z)==1 and dot(z,H)==3 for z in LINES)
    for g in ROOTS:
        assert {orient(reflect(x,g)) for x in ROOTS}==set(ROOTS)
        assert {reflect(x,g) for x in LINES}==set(LINES)
    generators = [v for v in ROOTS if v[0]==0]+[ROOTS[21]]
    reached = {h}
    todo = [h]
    while todo:
        x = todo.pop()
        for g in generators:
            y = reflect(x,g)
            if y not in reached:
                todo.append(y)
                reached.add(y)
    assert reached==set(LINES)
    print("63 root pairs, 576 lines, closure under reflections and transitivity checked.")
    counts = enumeration()
    triples = triple_counts()
    assert counts.keys()==triples.keys()
    print("nodes components orbit triples markings")
    for (k,l),(orbit,choices) in sorted(counts.items()):
        number = triples[k,l]
        assert number*len(LINES)==orbit*(2**k)*2*choices
        print(k,l,orbit,number,choices)
    print("All nine cases agree by double counting.")


if __name__=="__main__":
    verify()
