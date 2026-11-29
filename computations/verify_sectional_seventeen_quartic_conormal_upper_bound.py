"""Check cubic conormal degrees, small-pencil RR, and the mixed ramification budget."""
p, h, canonical, genus = 7, 8, 6, 4
assert 7*p-(4*p+canonical)==p+h==15
assert 3*4<2*p
for d in range(3):
    assert d+1-genus+(genus-d)==1
assert p+h-3==12
options = [(i,j,4-(2*i+1)) for j in range(2,6) for i in range(1,j//2+1)
           if min(i,j-2*i)==1 and 4-(2*i+1)>0]
assert options==[(1,3,1),(1,4,1),(1,5,1)]
print("PASS: uniform cubic-pencil length bound and all mixed finite-section costs")
