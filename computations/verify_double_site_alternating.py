"""Uniform rank tests at an alternating invertible P, over Q."""
from itertools import combinations, product
import numpy as np
import sympy as s
from flint import fmpz_mat
from verify_double_site_invertible import blocks


def coefficients():
    F,_,(A,B,C,D,P,R)=blocks()
    i,j,k,l,z=s.symbols('i j k l z')
    delta=i*l-j*k
    F=F.subs(dict(zip([*A[:3],*C[:3],*P],[0,i,j,0,k,l,0,1,-1,0])))
    U=F[:8,:8]
    T=(U.inv(method='DM')*delta**2).applyfunc(s.cancel)
    H=(delta**2*F[8:,8:]-F[8:,:8]*T*F[:8,8:]).expand()
    Y=(s.Matrix(list(H)).jacobian([*B[:3],*D[:3]])/delta).applyfunc(s.cancel)
    Y0=Y.subs(dict.fromkeys(R,0))
    L=(Y-Y0+z*Y0/delta).applyfunc(s.cancel)
    w=[*R,z]
    for entry in L:
        for mon in s.Poly(entry,i,j,k,l,*w,domain=s.QQ).monoms():
            if entry:
                assert sum(mon[:2])==sum(mon[2:4])==sum(mon[4:])==1
    coeff=s.Matrix.vstack(*[L.diff(x).reshape(1,384) for x in w])
    def evaluate(row):
        vals=coeff.subs(dict(zip([i,j,k,l],row)))
        assert all(x.is_Integer for x in vals)
        return vals
    # Use Python integers in tensor products and exact integer ranks.
    def tensor(row):
        return np.array([int(x) for x in evaluate(row)],dtype=object).reshape(5,64,6)
    return [tensor((1,t,1,t+1)) for t in range(7)],tensor((1,0,0,1))


def collect(N,d):
    groups={}
    for index,term in enumerate(product(range(N),repeat=d)):
        groups.setdefault(tuple(sorted(term)),[]).append(index)
    return list(groups.values())


def combine(M,table):
    return np.stack([M[...,idx].sum(axis=-1) for idx in table],axis=-1)


def on_line(A):
    W=np.array([[1,2],[-1,2],[5,4],[3,-4],[2,1]],dtype=object)
    S=(W.T@A.reshape(5,-1)).reshape(2,64,6).transpose(1,0,2).reshape(8,8,12)
    i,j=np.array(list(combinations(range(8),2))).T
    H=(S[i[:,None],i,:,None]*S[j[:,None],j,None,:]-
       S[i[:,None],j,:,None]*S[j[:,None],i,None,:]).reshape(784,2,6,2,6)
    M=combine(H.transpose(0,1,3,2,4).reshape(784,4,36),collect(6,2))
    return combine(M.transpose(0,2,1),collect(2,2)).reshape(784,63)


def cubics(A):
    # Fixed contractions; no probabilistic inference.
    rng=np.random.Generator(np.random.PCG64(71))
    B=rng.integers(-3,4,(340,3,64),dtype=np.int64).astype(object)
    C=rng.integers(-3,4,(340,6,3),dtype=np.int64).astype(object)
    H=B[:,None]@A@C[:,None]
    det=np.zeros((340,5,5,5),dtype=object)
    for i in range(3):
        for sign in (1,-1):
            det+=sign*(H[:,:,0,i][:,:,None,None]*H[:,:,1,(i+sign)%3][:,None,:,None]*
                       H[:,:,2,(i-sign)%3][:,None,None,:])
    return combine(det.reshape(340,-1),collect(5,3))


def verify():
    family,exception=coefficients()
    for method,degree,expected in [(on_line,4,(221,158,63)),(cubics,6,(203,168,35))]:
        vals=[method(X) for X in family[:degree+1]]
        def rank(M):
            return fmpz_mat(M.tolist()).rank()
        total=rank(np.hstack(vals))
        differences=rank(np.hstack([X-vals[0] for X in vals[1:]]))
        isolated=rank(method(exception))
        assert (total,differences,isolated)==expected
        assert total-differences==isolated==vals[0].shape[1]
        print('PASS over Q:',method.__name__,total,differences,isolated)


if __name__=='__main__':
    verify()
