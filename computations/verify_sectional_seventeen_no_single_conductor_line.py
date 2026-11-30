"""Check the F2 lattice, adjunction dimensions and cubic interpolation bounds."""
from itertools import combinations, combinations_with_replacement

def intersections(a,b):
    return -2*a[0]*b[0]+a[0]*b[1]+a[1]*b[0]-sum(x*y for x,y in zip(a[2:],b[2:]))

def main():
    h=(5,10,3,3,2,2,2,2,2,2)
    d=(2,4,1,1,1,1,1,1,1,1)
    assert (intersections(h,h),intersections(h,d),intersections(d,d))==(8,2,0)
    assert tuple(x-2*y for x,y in zip(h,d))==(1,2,1,1,0,0,0,0,0,0)
    assert 6*7//2-(4+11+3)==3
    quadratics=list(combinations_with_replacement(range(4),2))
    for triple in combinations(quadratics,3):
        shadow={tuple(sorted((*m,i))) for m in triple for i in range(4)}
        assert len(shadow)>8
    print("PASS: anticanonical restriction, three quadrics and exceptional mark bound")

if __name__=='__main__':
    main()
