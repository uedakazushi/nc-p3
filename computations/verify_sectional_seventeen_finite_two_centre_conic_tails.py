"""Count the conic pairs compatible with the vertical-section bound on each axis."""
from itertools import combinations, product

import verify_sectional_seventeen_matched_finite_vertex_profiles as vertex


def tail_capacity(parts, conic):
    start = common = vertical = 0
    prefixes = []
    for b,(dedicated,v) in enumerate(parts):
        shared = dedicated+v-int(b==0)
        size = shared+dedicated
        positive = sum(conic[1][start:start+size])
        start += size
        common += min(positive,shared)
        vertical += min(positive,shared,size-positive,dedicated)
        prefixes.append(positive)
        for k in range(size+1):
            assert min(k,size-positive)-max(0,k-positive) == min(k,size-k,positive,size-positive)
    assert start == 8
    return common,vertical,tuple(prefixes)


def main():
    survivors = {}
    before = 0
    for x,parts in vertex.profiles():
        if x != 2:
            continue
        conics = [q for q in vertex.labels() if q[0]==2 and
                  vertex.geometrical_degrees(parts,x,q)==(1,0)]
        pairs = [(f,g) for f,g in combinations(conics,2)
                 if not any(i*j for i,j in zip(f[1],g[1]))]
        before += bool(pairs)
        allowed = []
        for f,g in pairs:
            features = [tail_capacity(parts,q) for q in (f,g)]
            if all(v<=c-2 for c,v,p in features):
                assert all((c,v)==(2,0) for c,v,p in features)
                allowed.append(tuple(p for c,v,p in features))
        if allowed:
            survivors[parts] = allowed
    expected = {
        ((0,1),(0,1),(0,1),(1,0),(1,0),(1,0)):6,
        ((0,1),(0,1),(1,0),(1,0),(1,1)):2,
        ((0,2),(0,1),(1,0),(1,0),(1,0)):6,
        ((0,2),(1,0),(1,0),(1,1)):2,
    }
    assert before == 10 and {g:len(v) for g,v in survivors.items()} == expected
    for parts,pairs in survivors.items():
        for pair in pairs:
            multisets = []
            for prefixes in pair:
                selected = [positive for positive in prefixes if positive]
                multisets.append(tuple(sorted(selected)))
            expected_rows = [(1,2),(3,)] if (1,1) in parts else [(1,2),(1,2)]
            assert sorted(multisets) == expected_rows
    print('Verified ten profiles reduce to four, with conic-pair counts 6, 2, 6, 2.')


if __name__=='__main__':
    main()
