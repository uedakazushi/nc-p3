"""Symbolic diagonal flag restrictions and the two exceptional spectral surfaces."""
from itertools import product
import sympy as s
from flint import fmpz_mpoly_ctx
import numpy as np
import verify_two_mark_flags as flags

e,f,k,t,z = s.symbols('e f k t z')
ctx = fmpz_mpoly_ctx.get(('e','f','k','t','z'))


def odd(triangular):
    def N(a):
        return s.Matrix([[0,1],[a,0]])
    A,B,C,D = N(t),N(k*t),N(z),N(k*z)
    if triangular:
        C,D = s.Matrix([[1,1],[0,1/k]]),s.Matrix([[1,0],[k-1,k]])
    E,W = s.diag(e,f),s.diag(e*k,f/k)
    assert E*A*B==W*B*A and (E*C*D-W*D*C).applyfunc(s.cancel)==s.zeros(2)
    v = s.eye(2)-E
    up = (B*A).inv().T
    vp = up.inv()*(s.eye(2)-W)
    data = [(A,A,(up*A.T).T),(C,v*C,-D.inv()*up*A.T*B.T),
            (B,(-A.T.inv()*vp*D*C).T,-A.inv()*v*C*D),(D,vp*D,-C.inv()*A*B)]
    j = s.symbols('x:32')

    def blocks(i):
        a,g,h = data[i]
        res = [s.diag(0,a)]
        for n in range(2):
            m = s.zeros(3)
            m[0,1:],m[1:,0] = g[n,:],h[:,n]
            m[1:,1:] = s.Matrix(2,2,j[i*8+n*4:i*8+n*4+4])
            res.append(m)
        return res
    G,Q,F,P = map(blocks,range(4))
    S = []
    for a,b,c,d in product(range(3),repeat=4):
        if [a,b,c,d].count(0)==1:
            S.append((G[a]*F[c]-F[c]*G[a])[b,d]+(Q[b]*P[d]-P[d]*Q[b])[a,c])
    return s.Matrix(S).jacobian(j)


def polynomial(x):
    h = s.Poly(s.cancel(x),e,f,k,t,z,domain=s.ZZ)
    return ctx.from_dict({a:int(b) for a,b in h.terms()})


def determinant(M):
    # Bareiss elimination with row and column permutations.
    n = M.rows
    m = [[polynomial(x*k*t*z) for x in row] for row in M.tolist()]
    last,sign = ctx.constant(1),1
    for i in range(n-1):
        _,l,h = min((len(m[j][h]),j,h) for j in range(i,n)
                    for h in range(i,n) if m[j][h])
        if i!=h:
            for row in m:
                row[i],row[h] = row[h],row[i]
            sign = -sign
        if i!=l:
            m[l],m[i] = m[i],m[l]
            sign = -sign
        for a in range(i+1,n):
            for b in range(i+1,n):
                m[a][b] = (m[a][b]*m[i][i]-m[a][i]*m[i][b])/last
        last = m[i][i]
    return sign*m[-1][-1]


def symbolic():
    a,b,c,d = e*k-1,k*(1-e),k*(1-f),k**2*(f-k)
    S = (a+b*t+c*z+d*t*z)*(a+k*b*t+k*c*z+d*t*z)
    G = -a*c/k+(e*k**3+e*k**2+f*k**2+f*k-2*k**2*(e*f+1))*t-b*d/k*t**2
    for tri,form,den in [(False,S,k**2*t**2*z**2),(True,(k-1)*G,k*t**2)]:
        actual = determinant(odd(tri))
        expected = polynomial((k*t*z)**32*den**2*e**2*f**2/k**8)*polynomial(form)**4
        assert actual==expected
        print('PASS: diagonal restriction, triangular =',tri,flush=True)


def exceptional(f0,sigma,seed,rank,pairs):
    v = flags
    p = v.p
    assert p==101

    def make(x):
        return np.array([[x,1],[x*(sigma-x)-3*f0,sigma-x]]) % p
    v.E = np.diag([3,f0])
    v.W,v.Y = make(seed),make(seed+3)
    v.A,v.B = v.commutator_pair(v.w.inv(v.E)@v.Y % p)
    v.C,v.D = v.commutator_pair(v.w.inv(v.E)@v.W % p)
    v.R = v.intertwiner(v.W,v.Y.T,np.array([[13,35],[62,91]]))
    v.ab,v.cd = v.Flags(v.A,v.B),v.Flags(v.C,v.D)
    m = v.pairing(0,0)
    assert v.w.mat(m).rank()==rank
    for h in (v.cd.decode(m[0]),v.ab.decode(m.T[0])):
        assert v.w.mat(np.stack([v.I3,h,h@h]).reshape(3,9)).rank()==3
    rows = np.stack([v.pairing(i,j).flatten() for i,j in pairs])
    assert v.w.mat(rows).rank()==13
    print('PASS: f, sigma, rank =',f0,sigma,rank,'regular both ways, span 13.')


def verify():
    symbolic()
    names = 'E W Y A B C D R ab cd'.split()
    saved = {n:getattr(flags,n) for n in names}
    try:
        exceptional(5,8,2,3,[(90,87),(80,95),(79,0),(13,99),(85,28),(48,82),(90,8),
                              (66,44),(34,82),(69,41),(91,82),(53,50),(31,25)])
        exceptional(12,12,4,8,[(90,87),(82,86),(7,81),(95,26),(84,91),(90,8),(66,44),
                                (34,82),(86,11),(91,82),(53,50),(31,25),(39,98)])
    finally:
        for name,obj in saved.items():
            setattr(flags,name,obj)


if __name__=='__main__':
    verify()
