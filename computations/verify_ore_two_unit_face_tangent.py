"""Exact tangent certificate excluding the nonzero Jordan branch from Q.

The potential uses letters (u,x,y,t)=(0,1,2,3).  Normalize the nonzero
Jordan coefficient q to 1 by the common diagonal stabilizer of w_a, and
retain arbitrary a,p.  Work over Q[a,a^-1,p,(a^8-1)^-1].
This is a symbolic all-parameter certificate, not finite-field sampling.
"""
from collections import defaultdict
from itertools import product
import sympy as sp
from verify_ore_two_unit_face_layer import chart_tensor

AXES=range(4)
WORDS=tuple(product(AXES,repeat=4))
PAIRS=tuple(product(AXES,repeat=2))
PIVOT=tuple(i for i,(u,v) in enumerate(PAIRS) if u<v)
EXTRA=tuple(i for i in range(16) if i not in PIVOT)
a,p=sp.symbols('a p')
RANKS={(0,0):16,(0,1):24,(0,2):20,(0,3):8,(0,4):1,
       (1,0):24,(1,1):27,(1,2):16,(1,3):4,(2,0):20,
       (2,1):16,(2,2):6,(3,0):8,(3,1):4,(4,0):1}


def potential():
    return chart_tensor(a,p,1,0,0,0)


def tangent_blocks():
    vol=potential()
    blocks=defaultdict(list)
    for j,w in enumerate(WORDS):blocks[(w.count(1),w.count(2))].append(j)
    rows=defaultdict(list)
    for side in (0,1):
        order=[w[side:]+w[:side] for w in WORDS]
        coeff=dict(zip(order,[vol.get(w,0) for w in WORDS]))
        M=sp.Matrix([[coeff[l+r] for r in PAIRS] for l in PAIRS])
        core=M.extract(PIVOT,PIVOT)
        assert sp.factor(core.det()) == -1/a**4
        inv=core.inv();sel=sp.eye(16)
        assert all(sp.cancel(v)==0 for v in M.extract(EXTRA,EXTRA)-M.extract(EXTRA,PIVOT)*inv*M.extract(PIVOT,EXTRA))
        L=sel[list(EXTRA),:]-M.extract(EXTRA,PIVOT)*inv*sel[list(PIVOT),:]
        R=sel[:,list(EXTRA)]-sel[:,list(PIVOT)]*inv*M.extract(PIVOT,EXTRA)
        for i,j in product(range(10),repeat=2):
            w=PAIRS[EXTRA[i]]+PAIRS[EXTRA[j]]
            wt=(w.count(1),w.count(2))
            if wt not in blocks:continue
            row=[sp.expand(L[i,4*u+v]*R[4*r+s,j])
                 for k in blocks[wt] for u,v,r,s in [order[k]]]
            # The two-torus grading forces every other variable block to zero.
            for k in range(256):
                if k in blocks[wt]:continue
                u,v,r,s=order[k]
                assert sp.cancel(L[i,4*u+v]*R[4*r+s,j])==0
            if any(row):rows[wt].append(row)
    return blocks,rows


def ring_unit(z):
    if not z or z.has(p):return False
    num,den=sp.fraction(sp.cancel(z))
    allowed={a,a-1,a+1,a*a+1,a**4+1}
    for part in (num,den):
        const,factors=sp.factor_list(part,a)
        if not const:return False
        if any(f not in allowed for f,e in factors):return False
    return True


def eliminate_units(M):
    m=M.tolist();pivots=[]
    while m and m[0]:
        choices=[(sp.count_ops(z),i,j,z) for i,row in enumerate(m)
                 for j,z in enumerate(row) if z and not z.has(p)]
        if not choices:break
        _,i,j,pivot=min(choices,key=lambda z:z[:3])
        assert ring_unit(pivot),sp.factor(pivot)
        pivots.append(pivot)
        m[0],m[i]=m[i],m[0]
        for row in m:row[0],row[j]=row[j],row[0]
        m=[[sp.cancel(m[i][j]-m[i][0]*m[0][j]/pivot)
            for j in range(1,len(m[0]))] for i in range(1,len(m))]
    return len(pivots),m


def verify_quantum_degeneration():
    b,c,r=sp.symbols('b c r',nonzero=True)
    d=a+(r-1)*b/c
    e=-c*(r+1)/(r*d)-b*r/(a*d)
    sigma=sp.Matrix([[d,0],[b,a]])
    tau=sp.Matrix([[1/(r*d),0],[e,r/a]])
    assert all(sp.cancel(v)==0 for v in sigma*tau-tau*sigma)
    assert sp.cancel(b-c*(d-a)/(r-1))==0
    assert sp.cancel(e-c*(1/(r*d)-r/a)/(r-1))==0
    assert sp.cancel(e.subs(r,1)+2*c/a+b/a**2)==0
    q01,q02,q03,q12,q13,q23=d,1/(r*d),r,d*a,1/a,a/r
    faces=[q12*q23/q13,q03/(q02*q23),q01*q13/q03,q02/(q01*q12)]
    expected=[d*a**3/r,d*r**3/a,d/(a*r),1/(r*d**3*a)]
    assert all(sp.cancel(x-y)==0 for x,y in zip(faces,expected))
    assert sp.cancel(faces[1]/faces[2]-r**4)==0
    assert all(sp.cancel(x-y)==0 for x,y in zip([h.subs(r,1) for h in faces],[a**4,1,1,a**-4]))
    print('PASS: explicit flat Jordan-to-quantum family coefficient identities.')


def main():
    verify_quantum_degeneration()
    blocks,rows=tangent_blocks();total=0
    for wt,inds in sorted(blocks.items()):
        M=sp.Matrix(rows[wt]) if rows[wt] else sp.zeros(0,len(inds))
        rank,rem=eliminate_units(M)
        entries=[sp.cancel(z) for row in rem for z in row if z]
        if entries:
            def contains(z):return any(sp.cancel(e-z)==0 for e in entries)
            if wt==(0,1):
                assert rank==23
                assert contains((2*a-p)/a**4)
                assert contains((a**5+a-p)/a**5)
                # Their normalized difference is the unit a(a^4-1).
                assert sp.expand(a**5*(a**5+a-p)/a**5-a**4*(2*a-p)/a**4-a*(a**4-1))==0
            elif wt==(1,1):
                assert rank==26
                assert contains(p-2*a) and contains(p+2*a)
                # The difference is the unit 4a.
                assert sp.expand((p+2*a)-(p-2*a))==4*a
            else:raise AssertionError(wt)
            for i,j in product(range(len(rem)),repeat=2):
                for u,v in product(range(len(rem[0])),repeat=2):
                    assert sp.cancel(rem[i][u]*rem[j][v]-rem[i][v]*rem[j][u])==0
            rank+=1
        assert rank==RANKS[wt],(wt,rank)
        total+=rank
        print(wt,'variables',len(inds),'rank',rank)
    assert total==195
    print('PASS: tangent rank 195 over every a != 0, a^8 != 1, p arbitrary; affine tangent 61, projective tangent 60 < dim Q=62.')


if __name__=='__main__':main()
