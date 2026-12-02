#!/usr/bin/env python3
"""Exact finite control of the genus-two vertical-cluster proximity types.

Uses only the Python standard library.  This enumerates the two local blowup
operations, including intersections, and compares weighted dual trees together
with proximity.  It checks the combinatorial necessary conditions, not the
existence of an input system or an AS-regular window.  The independent general
proof is in sectional_seventeen_cubic_cone_genus_two_vertical_clusters.tex.
For a double-exceptional root, the attached old ruling has H-degree zero and
cannot be blown up; it stays fixed with (w,u)=(1,0), so it is omitted here.
"""
from itertools import combinations, permutations
from collections import defaultdict

def children(state):
    nodes, edges, history = state
    positive = [i for i,(d,w,u) in enumerate(nodes) if d>0]
    centres=[(i,) for i in positive]+[e for e in sorted(edges) if all(i in positive for i in e)]
    for parents in centres:
        new=list(nodes)
        w=sum(nodes[i][1] for i in parents)
        u=1+sum(nodes[i][2] for i in parents)
        for i in parents:
            d,wi,ui=new[i];new[i]=(d-1,wi,ui)
        j=len(new);new.append((1,w,u))
        ne=set(edges)
        if len(parents)==2:ne.remove(tuple(sorted(parents)))
        ne.update(tuple(sorted((i,j))) for i in parents)
        yield tuple(new),frozenset(ne),history+(parents,)

def canonical(state,root_exceptional):
    nodes,edges,history=state
    n=len(nodes)
    proximity=[(j,i) for j,parents in enumerate(history,1) for i in parents if i>0 or root_exceptional]
    out=[]
    for perm in permutations(range(1,n)):
        order=(0,)+perm; inv={old:new for new,old in enumerate(order)}
        out.append((tuple(nodes[i] for i in order),tuple(sorted(tuple(sorted((inv[a],inv[b]))) for a,b in edges)),tuple(sorted((inv[a],inv[b]) for a,b in proximity))))
    return min(out)

for N in (2,4):
    states=[(((2,1,0),),frozenset(),())]
    for k in range(N):states=[child for state in states for child in children(state)]
    good=[s for s in states if all(d==0 or u==(N//2)*w for d,w,u in s[0])]
    assert (len(states),len(good)) == {2:(3,2),4:(9,4)}[N]
    print('N',N,'all labelled histories',len(states),'terminal histories',len(good))
    for rexc in (False,True):
        groups=defaultdict(list)
        for s in good:groups[canonical(s,rexc)].append(s)
        print(' root_exceptional',rexc,'classes',len(groups))
        assert len(groups)==2
        for key,group in groups.items():
            s=group[0]
            print('  histories',len(group),'representative',s[2],'nodes(d,w,u)',s[0],'edges',sorted(s[1]))
    for s in good:
        assert s[0][0][0]==0
        assert sum(d*w for d,w,u in s[0])==2
        assert all((N//2)*w-u >= 0 for d,w,u in s[0])

print("PASS: two local proximity types for each centre count and nonnegative R coefficients; no geometric realization claim.")
