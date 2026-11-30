"""Check both exceptional bases and the refined rank-line mark budgets."""
def cls(m=0, **entries):
    return (m,*(entries.get(f"e{i}",0) for i in range(1,9)))
def add(a,b,sign=1):
    return tuple(x+sign*y for x,y in zip(a,b))
def product(a,b):
    return a[0]*b[0]-sum(x*y for x,y in zip(a[1:],b[1:]))
adjoint=cls(2,e1=-1,e2=-1,e3=-1)
first=cls(1,e1=-1,e3=-1)
second=cls(1,e2=-1,e3=-1)
stationary=cls(1,e1=-1,e2=-1)
kernel=cls(4,e1=-2,e2=-2,e3=-1,e4=-1,e5=-1,e6=-1)
late=[cls(**{f"e{i}":1}) for i in range(4,9)]
basis=[first,second,stationary,*late]
assert all(product(adjoint,b)==0 for b in basis)
assert all(product(b,c)==-int(i==j) for i,b in enumerate(basis) for j,c in enumerate(basis))
assert list(map(lambda b:product(kernel,b),basis)) == [1,1,0,1,1,1,0,0]
line=add(adjoint,stationary,-1)
for b in late[:3]:
    line=add(line,b,-1)
assert line==cls(1,e3=-1,e4=-1,e5=-1,e6=-1)
assert (20-2-1-2-13,20-2-1-1-13)==(2,3)
print("PASS: adjoint exceptional basis, contracted line and refined rank-line mark counts")
