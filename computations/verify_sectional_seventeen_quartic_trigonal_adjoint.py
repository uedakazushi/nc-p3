"""Check adjunction and exceptional-section budgets in the trigonal sextic model."""
def intersect(a,b):
    return a[0]*b[0]-sum(x*y for x,y in zip(a[1:],b[1:]))
def add(a,b,scale=1):
    return tuple(x+scale*y for x,y in zip(a,b))
X=(6,-3,-2,-2,-2)
K=(-3,1,1,1,1)
M=(1,0,0,0,0)
f=(1,-1,0,0,0)
e=(0,1,0,0,0)
adj=add(K,X)
line=add(adj,f,-2)
vertical=add(adj,e,-1)
assert line == (1,0,-1,-1,-1) and intersect(X,line)==0
assert vertical == (3,-3,-1,-1,-1)
assert intersect(X,e)==intersect(X,vertical)==intersect(X,f)==3
assert intersect(adj,e)==2
assert all(6-3-2*i != 0 for i in range(4))
for i in range(2,5):
    residual=list(f);residual[i]=-1
    assert intersect(X,residual)==1
print("PASS: trigonal canonical class, mandatory line, vertical adjoint and three simple contacts")
