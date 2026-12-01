"""Necessary centre conditions for a smooth five-centre carrier conic."""
from collections import Counter
from itertools import product, combinations
from pathlib import Path
import runpy

base = Path('computations/verify_sectional_seventeen_matched_exceptional_fibre_budget.py')
families = runpy.run_path(str(base))['rows']
summary = Counter()
patterns = Counter()
pair_possible = Counter()
for profile, x, _ in families():
    t = [b[0] for b in profile]
    eps = [b[1] - (j == 0) for j, b in enumerate(profile)]
    a = [u+e for u,e in zip(t,eps)]
    n = [u+c for u,c in zip(t,a)]
    line = [e + ((x-2) if j == 0 else 0) for j,e in enumerate(eps)]
    choices = set()
    for q in product(*(range(k+1) for k in n)):
        if sum(q) != 5 or sum(min(k,c) for k,c in zip(q,a)) != 3:
            continue
        if sum(min(k,u) for k,u in zip(q,t)) != 2:
            continue
        if sum(min(k,l) for k,l in zip(q,line)) > 2:
            continue
        assert all(not u or k in (0, c+u) for k,c,u in zip(q,a,t))
        chosen = sorted((t[j] for j in range(len(t)) if q[j] and t[j]))
        assert chosen in ([2], [1,1])
        choices.add(q)
    # Two distinct smooth plane conics share at most four cluster positions.
    pairs = [(u,v) for u,v in combinations(choices,2)
             if sum(min(i,j) for i,j in zip(u,v)) <= 4
             and all(i+j >= k for i,j,k in zip(u,v,n))]
    if pairs:
        assert sorted(b for b in t if b) == [1,1,1]
    pair_possible[x,bool(pairs)] += 1
    summary[x,bool(choices)] += 1
    patterns[x] += len(choices)
print('Five-centre conic carrier', sorted(summary.items()), sorted(patterns.items()))

print('Two carrier conics', sorted(pair_possible.items()))
assert [summary[x,True] for x in (2,3,4)] == [14,12,8]
assert [pair_possible[x,True] for x in (2,3,4)] == [6,4,0]
