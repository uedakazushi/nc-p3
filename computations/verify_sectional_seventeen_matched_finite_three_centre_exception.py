"""Finite three-centre M=1 census and common-line intersection tests."""
from itertools import product

from sectional_matched_vertex_profiles import (
    tails, profiles, labels, geometrical_degrees, census,
)


def whole_chain_lines(parts):
    lengths = [2*t+v-int(b == 0) for b,(t,v) in enumerate(parts)]
    # For x=3, L passes v_b positions at every support.
    for use in product((0,1), repeat=len(parts)):
        flags = [n*u for n,u in zip(lengths,use)]
        if sum(flags) != 4:
            continue
        if sum(v*u for (t,v),u in zip(parts,use)) > 1:
            continue
        # The old class has plane degree 3 and is nef.
        if sum((t+v-int(b == 0))*u for b,((t,v),u) in enumerate(zip(parts,use))) > 3:
            continue
        yield tuple(u for n,u in zip(lengths,use) for _ in range(n))


def representatives(parts):
    relevant = [(p, geometrical_degrees(parts,3,p)) for p in labels()]
    for (p,pg),(q,qg) in product(relevant, repeat=2):
        if (pg,qg) != ((0,1),(1,0)):
            continue
        if p[0]*q[0]-sum(a*b for a,b in zip(p[1],q[1])) == 4:
            yield p,q


def line_degree(label, m):
    return label[0]-sum(a*b for a,b in zip(label[1],m))


marked = [p for x,p,_ in census()[1] if x == 3 and
          sum(t>0 and v==0 for t,v in p[1:]) == 1]
assert len(marked) == 6
only = ((1,1),(0,1),(1,0),(1,1))
for parts in marked:
    extra_line = any(line_degree(p,m)==line_degree(q,m)==0 for m in whole_chain_lines(parts)
                     for p,q in representatives(parts))
    extra_mixed = any(t*v for t,v in parts[1:])
    assert (extra_line or extra_mixed) == (parts == only)
    print(parts, "additional mixed predecessor", extra_mixed, "possible line", extra_line)

# At the remaining profile every predecessor chain has image outside the two axes.
cuts = (0,3,5,6)
possible = [(p,q) for p,q in representatives(only)
            if all(w[1][i] == w[1][i+1] for w in (p,q) for i in cuts)]
assert possible == [((2,(1,1,1,0,0,0,0,0)), (2,(0,0,0,0,0,1,1,1)))]
print("Only pencil multiplicities:", possible[0])

p,q=possible[0]
assert p[0]+q[0]-4 == 0
assert tuple(1-a-b for a,b in zip(p[1],q[1])) == (0,0,0,1,1,0,0,0)
print("The residual axis-plane divisor contains the required exterior predecessor.")
