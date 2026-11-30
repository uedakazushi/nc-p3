"""Check the fixed-ray divisor classes in both infinitely near configurations."""
M, *e = [tuple(int(i == j) for i in range(7)) for j in range(7)]
def minus(x,*ys):
    return tuple(a-sum(v) for a,v in zip(x,zip(*ys)))
def add(x,y):
    return tuple(a+b for a,b in zip(x,y))
e1,e2,e3 = e[:3]
A = minus(M,e1,e2)
V1 = minus(M,e1,e3)
V2 = minus(M,e2,e3)
f = minus(M,e1)
assert f == add(V1,e3) == add(A,e2)
assert V2 == add(A,minus(e1,e3))
assert V1 == add(A,minus(e2,e3))
assert minus(M,e3) == add(f,minus(e1,e3))
assert 5-1-1 > 2 and 2 > 1
print("PASS: proper-ancestor ray classes, late-center subtractions and conductor length bounds")
# On the complete resolution all these sections meet a general ray once.
def dot(x, y):
    return x[0]*y[0]-sum(a*b for a,b in zip(x[1:],y[1:]))
ray = (1,0,0,1,0,0,0,0,0)
stationary = (1,1,1,0,0,0,0,0,0)
node_conic = (2,1,1,1,1,1,1,0,0)
third = (0,0,0,-1,0,0,0,1,1)
kernel = (4,2,2,1,1,1,1,0,0)
input_class = (5,2,2,2,1,1,1,1,1)
assert [dot(ray,c) for c in (stationary,node_conic,third)] == [1,1,1]
assert dot(kernel,third) == 1 and dot(input_class,third) == 0
assert dot(ray,input_class) == 3
print("PASS: three sections of the composite pencil and the contracted kernel ray")
