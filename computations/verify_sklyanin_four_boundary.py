"""Exact order-four chart and all four root counts, including the two CM cases."""
from collections import Counter
from itertools import product
import sympy as s
import verify_sklyanin_four_inputs as core


def boundary():
    c = s.Symbol("c")
    x = s.symbols("x:4")
    I = s.eye(4)
    a = (None, 1, -1, c)
    p = (None, 1, (1+c)/(1-c), 2/(1-c))
    l = (None, 1, 1, 0)
    rows, w = [], {}
    for i,j,k in core.cycles:
        h = a[i]
        rows += [x[0]*I[i,:]-x[i]*I[0,:]-h*(x[j]*I[k,:]+x[k]*I[j,:]),
                 x[j]*I[k,:]-x[k]*I[j,:]-x[0]*I[i,:]-x[i]*I[0,:]]
        core.zero((1+h)*p[i]-(1-a[k])*p[k])
        core.zero(l[j]-l[k]-h*l[i])
        core.zero((1+h)*l[i]-(1-a[j])*l[j])
        for word,value in [((0,i,0,i),p[i]), ((0,i,j,k),-(1+h)*p[i]/s.S(2)),
                           ((0,i,k,j),(1-h)*p[i]/s.S(2)), ((j,k,j,k),h*p[i])]:
            for _ in range(4):
                core.zero(w.get(word,value)-value)
                w[word] = value
                word,value = word[1:]+word[:1], -value
    M = s.Matrix.vstack(*rows)
    r = ((1+c)*x[2]**2+2*x[3]**2)/(c-1)
    for i,j,k in core.cycles:
        t = M[[2*i-2,2*i-1,2*j-2,2*j-1],:].det(method='domain-ge')
        core.zero(s.expand(t).subs(x[0]**2,-r-x[2]**2-x[3]**2).subs(x[1]**2,r))
    for u,v in product(range(4),repeat=2):
        assert all((u,v,i,i) not in w for i in range(4))
        for i,j,k in core.cycles:
            A,B,C,D = [w.get((u,v,s,t),0) for s,t in [(0,i),(i,0),(j,k),(k,j)]]
            core.zero(C+D+a[i]*(A-B))
            core.zero(C-D+A+B)
    print('PASS: last three minors, top tensor and central identities over QQ(c)')


def roots(m):
    # V = E[4]. For m=4 multiplication by i on Z[i]/4.
    # For m=3 multiplication by a primitive cube root on Z[w]/4.
    V = list(product(range(4),repeat=2))
    t = (2,2) if m == 4 else (2,0)

    def act(k,r):
        x,y = r
        for _ in range(k%m):
            if m == 2:
                x,y = -x,-y
            if m == 3:
                x,y = -y,x-y
            if m == 4:
                x,y = -y,x
        return (x%4,y%4)

    def mul(x,y):
        k,r = x
        j,v = y
        return ((k+j)%m,tuple((a+b)%4 for a,b in zip(r,act(k,v))))

    def inv(x):
        k,(a,b) = x
        return (-k%m,act(-k,(-a,-b)))

    def nak(x):
        k,r = x
        if k and m == 3:
            return 3
        if m == 4 and k%2:
            fixed = any(all((u-v)%2 == 0 for u,v in zip(mul(x,(0,q))[1],q)) for q in V)
            assert (nak(mul(x,x)) == -1) == fixed
            return -1 if fixed else 4
        r2 = tuple(2*a%4 for a in r)
        return 1 if r2 == (t if m in (2,4) else (0,0)) else -1

    G = list(product(range(m),V))
    classes = Counter()
    remain = set(G)
    while remain:
        x = min(remain)
        orbit = {mul(mul(g,x),inv(g)) for g in G}
        assert orbit <= remain and {nak(y) for y in orbit} == {nak(x)}
        classes[nak(x)] += 1
        remain -= orbit
    assert classes == {1:{1:4,-1:12},2:{1:3,-1:11},3:{1:2,-1:4,3:2},
                       4:{1:2,-1:9,4:2}}[m]
    print('PASS:',len(G),'elements,',sum(classes.values()),'classes',dict(classes))


if __name__ == "__main__":
    core.matrices(s.Symbol("c"))
    boundary()
    for m in range(1,5):
        roots(m)
