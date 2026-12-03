"""Compute the quadratic deformation obstruction of the two shift structures of the original Clifford example."""
from itertools import combinations_with_replacement,product
import numpy as np
from flint import fmpq_mat, fmpq
from verify_five_frame_contact_first import fmat, pivotcols, nullspace

def W(q):
    pairs=list(combinations_with_replacement(range(4),2))
    quartics=list(combinations_with_replacement(range(4),4))
    equations=np.zeros((40,35),dtype=int)
    for t,row in enumerate(q):
        for j,pair in enumerate(pairs):
            for k,other in enumerate(pairs):
                equations[10*t+j,quartics.index(tuple(sorted(pair+other)))]+=row[k]
    generator=nullspace(fmat(equations))
    assert generator.ncols()==1
    return np.array([generator[quartics.index(tuple(sorted(x))),0] for x in product(range(4),repeat=4)],dtype=object).reshape(4,4,4,4)

def cut(array,offset):
    return fmat(array.transpose(tuple((i+offset)%4 for i in range(4))).reshape(16,16))

def sub(M,rows,cols):
    return fmpq_mat([[M[i,j] for j in cols] for i in rows])

def cut_data(M):
    rows=pivotcols(M.transpose());cols=pivotcols(M)
    inv=sub(M,rows,cols).inv();g=fmpq_mat(16,16)
    for i,c in enumerate(cols):
        for j,r in enumerate(rows):g[c,r]=inv[i,j]
    return nullspace(M.transpose()).transpose(),g,nullspace(M)

def col(mat):
    return [a for row in mat.tolist() for a in row]

def calc(q):
    w=W(q);data=[cut_data(cut(w,i)) for i in range(2)]
    def derivative(v):
        return sum([col(L*cut(v,i)*R) for i,(L,B,R) in enumerate(data)],[])
    units=np.eye(256,dtype=int).reshape(-1,4,4,4,4)
    full=fmpq_mat([derivative(v) for v in units]).transpose()
    cok=nullspace(full.transpose()).transpose()
    seen=set();vecs=[]
    for spot in product(range(4),repeat=4):
        if spot in seen:continue
        orbit=[spot]
        while (orbit[-1][1:]+orbit[-1][:1])!=spot:
            orbit.append(orbit[-1][1:]+orbit[-1][:1])
        seen.update(orbit)
        if len(orbit)%2:continue
        el=np.zeros((4,4,4,4),dtype=int)
        for i,term in enumerate(orbit):el[term]=(-1)**i
        vecs.append(el)
    mode=fmpq_mat([derivative(v) for v in vecs]).transpose()
    lifted=nullspace(mode)
    tangent=np.array(lifted.tolist(),dtype=object).T @ np.array(vecs).reshape(-1,256)
    gauges=[]
    for i,j in product(range(4),repeat=2):
        v=np.full(w.shape,fmpq(0),dtype=object)
        for t in range(4):
            np.moveaxis(v,t,0)[i]+=(-1)**t*np.moveaxis(w,t,0)[j]
        gauges.append(v.ravel())
    assert full.rank() == 180 and fmat(gauges).rank() == 15
    selected=[i-16 for i in pivotcols(fmat(np.vstack((gauges,tangent))).transpose()) if i>=16]
    vectors=tangent[selected].reshape(-1,4,4,4,4)
    perm=[1,0,3,2]
    swapped=vectors
    for axis in range(1,5):
        swapped=swapped.take(perm,axis=axis)
    assert all(a==b for a,b in zip(w.ravel(),w[np.ix_(perm,perm,perm,perm)].ravel()))
    for sign in (1,-1):
        part=(vectors+sign*swapped).reshape(-1,256)
        pivots=pivotcols(fmat(np.vstack((gauges,part))).transpose())
        lifts=[a-16 for a in pivots if a>=16]
        assert len(lifts) == (2 if sign == 1 else 4)
        Q=[]; selected_vectors=part[lifts].reshape(-1,4,4,4,4)
        for j,k in combinations_with_replacement(range(len(lifts)),2):
            cols=[]
            for i,(L,B,R) in enumerate(data):
                J,K=cut(selected_vectors[j],i),cut(selected_vectors[k],i)
                cols+=col(L*(J*B*K+K*B*J)*R)
            Q.append(cols)
        forms=cok*fmpq_mat(Q).transpose()
        assert forms.rank() == 1
        row=next(row for row in forms.tolist() if any(row))
        h=fmpq_mat(len(lifts),len(lifts))
        for val,(j,k) in zip(row,combinations_with_replacement(range(len(lifts)),2)):
            h[j,k]=h[k,j]=val
        assert h.rank() == len(lifts)
        print("PASS: involution eigenvalue", sign, "odd dimension and Hessian rank", len(lifts))
if __name__=='__main__':
    pairs=list(combinations_with_replacement(range(4),2))
    q=[[0]*10 for _ in range(4)]
    for a,pairs0 in enumerate([[(0,0)],[(1,1)],[(2,2),(0,3),(0,1)],[(3,3),(1,2),(0,1)]]):
        for ij in pairs0:q[a][pairs.index(ij)]=1
    calc(q)
