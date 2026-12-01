"""Check the residual class, including the successive-center interpretation."""
from itertools import product

# Classes d h - sum(m_i e_i), in order b,b',v,v',w,w',C,E.
F = (2,1,1,0,0,0,0,1,0)
L = (1,0,0,0,0,0,0,1,1)
H = (4,1,1,1,1,1,1,1,1)

def ip(x,y):
    return x[0]*y[0]-sum(a*b for a,b in zip(x[1:],y[1:]))

for near, through_c, through_e in product((False,True),repeat=3):
    if near and through_e and not through_c:
        continue
    J = (1,1,1,0,0,0,0,int(through_c),int(through_e))
    if through_c:
        assert ip(F,J) < 0
        continue
    residual = tuple(f-l-j for f,l,j in zip(F,L,J))
    assert residual == (0,0,0,0,0,0,0,0,-1-int(through_e))
    assert ip(H,J) == 2-int(through_e)
    if near:
        assert not through_e
assert ip(H,L)==2 and ip(F,L)==1 and ip(F,F)==1
print('Three conductor sheets and the one- or two-fold unselected terminal class verified.')
