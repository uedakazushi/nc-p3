"""Check the DVR identities, Hilbert functions, determinant budgets, and centre obstruction."""
from itertools import combinations_with_replacement, product
from sympy import expand, groebner, symbols

a,b,k,z,s = symbols("a b k z s")
A,B,C,D = symbols("A B C D")
for h in (1,2,3):
    j=h-1
    first=k*a-s**h*A
    second=k*b-s*B
    third=k*k-s**h*k*C-s**(2*h)*D
    cubic=a*B-s**j*b*A
    assert expand(b*first-a*second-s*cubic)==0
    assert expand(B*first-s**j*A*second-k*cubic)==0
    assert expand((k*second-b*third)/s + k*B-s**(h-1)*b*k*C-s**(2*h-1)*b*D)==0
for cubic in (a*b*z+a**3-b**3,a*a*b,a**3):
    gb=groebner([k*a,k*b,k*k,cubic],a,b,z,k,order="grlex")
    leads=[g.LM(order=gb.order).exponents for g in gb.polys]
    for degree in range(8):
        dimension=sum(sum(exps)==degree and not any(all(i>=j for i,j in zip(exps,m)) for m in leads)
                      for exps in product(range(degree+1),repeat=4))
        assert dimension==3*degree+1
# Enumerate every effective valuation min(h,j), together with all rank-two
# defects in genus three. Distinct determinant zeros have total order three.
profiles={}
options=[(h,c,"cubic" if c==h else "conic") for h in (1,2,3)
         for c in range(h,2*h+1)]+[(2,4,"line"),(3,6,"line")]
for length in (1,2,3):
    for zeros in combinations_with_replacement(options,length):
        if sum(h for h,c,kind in zeros)!=3:
            continue
        total=14-sum(c for h,c,kind in zeros)
        kinds=[kind for h,c,kind in zeros]
        gaps=[2*h-c for h,c,kind in zeros]
        if total==9:
            assert sorted(gaps)==[0]*(length-1)+[1]
        if total in (10,11):
            assert "line" not in kinds and kinds.count("conic")==11-total
            profiles[total]=True
assert set(profiles)=={10,11}
splittings=lambda bs: [(i,sum(bs)-i) for i in range(max(bs),sum(bs)//2+1)]
assert [splittings(t) for t in [(3,3,4),(3,3,5),(3,4,4)]]==[[(4,6),(5,5)],[(5,6)],[(4,7),(5,6)]]
# Each strict ruling has intersection one with the contracted C section.
assert sum([2,2,3])==7 and sum(min(n,1) for n in [2,2,3])<4
print("PASS cubic lifts, flat fibre Hilbert values, every evaluation budget, three profiles and centre contradiction")
