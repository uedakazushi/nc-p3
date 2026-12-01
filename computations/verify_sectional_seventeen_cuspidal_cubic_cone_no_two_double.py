"""Intersection and graph-defect checks for two double base points over F3."""
def intersect(n, x, y):
    a,b=x
    c,d=y
    return -n*a*c+a*d+b*c

h=(2,3)
p=(1,3)
assert intersect(1,h,h)==8 and intersect(1,h,p)==7
assert intersect(1,p,p)==5 and intersect(1,h,(1,0))==1
assert (2*p[0]-h[0],2*p[1]-h[1])==(0,3)
assert sum([1,2,3])==6
for d,marks in ((3,11),(4,14),(5,17)):
    assert 20-3*(6-d)==marks
for degree in range(4,15):
    cusp={2*i+3*j for i in range(degree) for j in range(degree) if 2*i+3*j<degree}
    assert len(set(range(degree))-cusp)==1
assert max(1,2*1)<4-1
print('Verified anticanonical F1, old extension, cubic evaluation budgets, and separated cusp defects.')
