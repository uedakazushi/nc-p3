"""Check all possible classes of an ADE fundamental cycle in the six-centre plane basis."""
from itertools import product

answer=set()
for d in range(3):
    # |m_i| <= sqrt(d*d+2) <= sqrt(6).
    for m in product(range(-2,3), repeat=6):
        if sum(m)!=3*d or sum(x*x for x in m)!=d*d+2:
            continue
        j=4*d-sum(m[:5])
        answer.add((d,j))
        if d==0:
            assert sorted(m)==[-1,0,0,0,0,1]
        elif d==1:
            assert sorted(m)==[0,0,0,1,1,1]
        else:
            assert m==(1,)*6
assert answer=={(0,-1),(0,0),(0,1),(1,1),(1,2),(2,3)}
print("All signed six-centre fundamental-cycle classes and adjoint degrees verified.")

def intersection(left, right):
    return left[0] * right[0] - sum(a * b for a, b in zip(left[1:], right[1:]))


def add(*terms):
    return tuple(sum(c * v[i] for c, v in terms) for i in range(len(terms[0][1])))


# Signed coefficient basis (h, A1,...,A5, old unused, T1,T2,T3).
h = (1,) + (0,) * 9
p = (3,) + (-1,) * 6 + (0,) * 3
j = (4,) + (-1,) * 5 + (0,) * 4
H = (4,) + (-1,) * 5 + (0,) + (-1,) * 3
canonical = (-3,) + (1,) * 9
canonical_B = add((1,h),(-1,H))
assert [intersection(x,y) for x,y in [(H,H),(canonical_B,H),(canonical_B,canonical_B)]] == [8,-4,1]
from itertools import combinations
for omitted in combinations(range(1,6), 2):
    z = tuple(1 if i == 0 else -int(i in omitted or i == 6) for i in range(10))
    assert (intersection(j,z),intersection(p,z),intersection(z,z)) == (2,0,-2)
    u = add((1,canonical),(2,H),(-2,p),(1,z))
    assert u == (0,)+tuple(int(i not in omitted) for i in range(1,6))+(2,)+(-1,)*3

print("Conductor, adjoint and matched-chain coefficient identities verified.")
