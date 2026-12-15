"""A common third-layer pencil over QQ[t,t^-1], including both special slices."""
from itertools import combinations_with_replacement, product

from verify_long_site_sides import blocks, keep, weights, pairs, middle
from verify_long_site_uniform import inputs, a, t, s, zero, sing, run, matrix
from verify_long_site_projections import third, e

corners = [0, 3, 5, 8]


def pencil():
    full, F, G = inputs(include_full=True)
    for z in full:
        s.Poly(s.cancel(t**2*z), t, *a, domain=s.QQ)
    for sign in [1,-1]:
        v, q, Y = third([e,e,e,sign*e])
        b = s.symbols("b:"+str(len(v)))
        assert len(v)==16-sign
        q = q.xreplace(dict(zip(v,b)))
        Y = Y.xreplace(dict(zip(v,b)))
        if sign==-1:
            assert (q[2]-(b[1]-b[3])*(b[0]-b[1]+b[14]-b[3])).expand()==0
            Y = Y.subs(b[1],b[3])
            assert not Y.has(b[0]) and not q[:2,:].has(b[0],b[1])
            b = b[2:]
        else:
            assert (q[2]-2*(q[0]+q[1])).expand()==0
        sub = dict(zip(b,a))
        zero(q[:2,:].xreplace(sub)-s.Matrix([F,G]).subs(t,sign))
        zero(Y.xreplace(sub)-full.subs(t,sign))

    full[9,:] += full[14,:]
    rows = [i for i in range(17) if i!=14]
    cols = [i for i in range(19) if i not in (11,14,17)]
    # Reconstruct every omitted row and column with Laurent coefficients.
    def dependence(H, indices):
        stacked = s.Matrix.vstack(*(H.diff(z) for z in a))
        deleted = [j for j in range(H.cols) if j not in indices]
        left = stacked[:,indices]
        piv = left.T.rref()[1]
        assert len(piv)==16
        C = (left[piv,:].inv()*stacked.extract(piv,deleted)).applyfunc(s.cancel)
        for c in C:
            assert s.cancel(c).as_numer_denom()[1].as_coeff_exponent(t)[0].is_number
        zero(H[:,indices]*C-H[:,deleted])
    dependence(full.T,rows)
    dependence(full,cols)
    L = full.extract(rows,cols)
    weights(L)
    print("PASS: both exceptional specializations, full rank-preserving compression",flush=True)
    return L,F,G


def chart(L,F,G,i):
    opp = {0:5,3:8,5:0,8:3}[i]
    sub = {a[i]:1,a[opp]:s.solve(F.subs(a[i],1),a[opp])[0]}
    zero(s.Matrix([F.xreplace(sub)]))
    M = L.xreplace(sub).applyfunc(s.cancel)
    for _ in range(6):
        u,v = next((u,v) for u,v in product(range(M.rows),repeat=2)
                   if M[u,v]!=0 and M[u,v].free_symbols<={t}
                   and s.factor(M[u,v]).as_coeff_exponent(t)[0].is_number)
        M = (M-M[:,v]*M[u,:]/M[u,v]).expand()
        M.row_del(u)
        M.col_del(v)
    Z = M.applyfunc(lambda z:s.cancel(t**8*z).expand())
    for z in Z:
        s.Poly(z,t,*a,domain=s.QQ)
    H = (t*G).expand().xreplace(sub).expand()
    v = [z for j,z in enumerate(a) if j not in (i,opp)]
    return Z,H,v


def corner_test(L,F,G,i):
    Z,H,v = chart(L,F,G,i)
    j,k,c,d,x,y = {0:(2,6,10,14,3,8),3:(2,4,10,13,0,5),
                   5:(7,4,11,13,8,3),8:(7,6,11,14,5,0)}[i]
    n = [j,c,k,d]
    E = [z for z in v if z not in [a[l] for l in n+[1,9,12,x,y]]]
    E += [a[x]+a[j]**2,t*a[y]+a[k]**2]
    E += ([a[1]-2*a[12],a[9]-t*a[12]] if i in (0,5)
          else [a[1],a[9]+t*a[12]])
    E += [a[l]*a[m] for l,m in combinations_with_replacement([j,k,c,d,12],2)
          if l!=m or l not in (j,k)]
    src = [f"ring rr=0,({sing(v)},t,g),dp;option(redSB);ideal U=t*g-1;",
           matrix("M",Z),f"ideal J=std(U+ideal({sing([H])})+minor(M,1));",
           f"ideal K=std(U+ideal({sing(E)}));",
           "size(reduce(J,K));size(reduce(K,J));"]
    run(src,[0,0])
    # The chosen positive grading leaves the normalized chart invariant.
    wt = {l:1 if l in n else 2 if l in (x,y,1,9,12) else 3 for l in range(15)}
    for sign in [1,-1]:
        B = Z.subs(t,sign)
        u,w = s.symbols('u:10'),s.symbols('w:10')
        eqs = [u[r]-w[c]-sum(wt[l]*m for l,m in enumerate(mon))
               for r,c in product(range(10),repeat=2) if B[r,c]!=0
               for mon in s.Poly(B[r,c],*a).monoms()]
        assert s.linsolve(eqs,u+w)!=s.EmptySet
        assert {sum(wt[l]*m for l,m in enumerate(mon))
                for mon in s.Poly(H.subs(t,sign),*a).monoms()}=={4}
        base = {a[l]:l+13 for l in n}
        origin = dict.fromkeys(base,0)
        assert H.xreplace(origin)==0
        src = [f"ring rr=0,({sing([z for z in v if z not in base])}),dp;",
               matrix("M",B.xreplace(origin)),matrix("N",B.xreplace(base)),
               "dim(std(minor(M,2)));dim(std(minor(M,3)));dim(std(minor(M,4)));",
               f"ideal G=std(ideal({sing([H.subs(t,sign).xreplace(base)])}));",
               "N=reduce(N,G);dim(std(G+minor(N,3)));"]
        run(src,[1,3,3,1])
    print("PASS: corner", i, "scheme and dimensions",flush=True)


def rank_ideals(src,M,rank=6):
    caps = []
    for i,B in enumerate(blocks(M)):
        B = (t**2*B).expand() if t in M.free_symbols else B
        src.append(matrix("M"+str(i),B))
        caps.append(min(B.shape))
        for r in range(caps[-1]+1):
            src.append(f"ideal I{i}{r}="+("0;" if r==caps[-1]
                       else f"std(minor(M{i},{r+1}));"))
    assert sum(caps)>=rank
    for v in product(*(range(c+1) for c in caps)):
        if sum(v)==rank:
            yield v,"+".join(f"I{i}{r}" for i,r in enumerate(v))


def individual(L):
    for ix in pairs:
        var = [a[i] for i in ix]
        src = [f"ring rr=0,({sing(var)},t,g),dp;ideal J=t*g-1;",
               f"ideal V=ideal({sing(var)});"]
        parts = list(blocks(keep(L,ix)))
        assert len(parts)==6
        for R in parts:
            assert R.to_DM().rank()==1
            src.append(f"ideal K=std(J+ideal({sing((R*t**2).expand())}));"
                       "size(reduce(V,K));kill K;")
        run(src,[0]*6)


def adjacent(L):
    for p,q in product(pairs[:2],pairs[2:]):
        var = [a[j] for j in p+q]
        src = [f"ring rr=0,({sing(var)},t,g),dp;ideal J=t*g-1;",
               f"ideal V=ideal({sing(var[:2])})*ideal({sing(var[2:])});"]
        checks = []
        for _,expr in rank_ideals(src,keep(L,p+q)):
            src.append(f"ideal K=std(J+{expr});size(reduce(V^5,K));kill K;")
            checks.append(0)
        run(src,checks)
        for sign in [1,-1]:
            src = [f"ring rr=0,({sing(var)}),dp;"]
            checks = []
            X = keep(L,p+q).subs(t,sign)
            assert X.xreplace(dict(zip(var,[3,7,11,13]))).rank()==10
            for _,expr in rank_ideals(src,X,8):
                src.append(f"dim(std({expr}))<=2;")
                checks.append(1)
            run(src,checks)


def one_side(L,F,G,first):
    idx = sum(pairs[:2] if first else pairs[2:],[])
    group = idx+middle
    var = [a[j] for j in group]
    X = keep(L,group)
    eq = (F if first else G*t).expand().xreplace(dict.fromkeys(set(a)-set(var),0))
    b,c = (a[12],a[9]) if first else (a[9],a[12])
    assert s.hessian(eq,var[:4]).det().as_coeff_exponent(t)[0].is_number
    assert s.hessian(eq,var[:4]).det()!=0
    sol = {b:0,var[0]:s.solve(eq,var[0])[0]}
    assert X.xreplace(sol).to_DM().rank()==6
    src = [f"ring rr=0,({sing(var)},t,g,h,l),dp;option(redSB);",
           f"ideal J=t*g-1,{sing([eq])};ideal V=ideal({sing(var[:4])})*{b};"]
    checks = []
    active = []
    for v,expr in rank_ideals(src,X):
        if v==(2,2,2):
            active.append(expr)
        else:
            src.append(f"ideal K=std(J+{expr});size(reduce(V^3,K));kill K;")
            checks.append(0)
    expr, = active
    for z in var[:4]:
        # a10=a11=0 or a13=a14=0 leaves no active group coordinate.
        src.append(f"ideal K=std(J+{expr}+ideal({b}*h-1,{z}*l-1));")
        src.append(f"size(reduce(ideal(t^2-1,{c}),K));kill K;")
        checks.append(0)
    for sign in [1,-1]:
        for j in [0,2]:
            k = 2-j
            u = int((j==0)==(sign==1)) if first else int(sign==1)
            w = (u if first else int((j==2)==(sign==1))*sign)
            eqs = [c,var[k],var[k+1],var[j]-u*var[j+1],a[1]-2*w*b]
            src.append(f"ideal K=std(J+{expr}+ideal({b}*h-1,t-({sign}),{var[j+1]}*l-1));")
            src.append(f"size(reduce(ideal({sing(eqs)}),K));kill K;")
            checks.append(0)
            sub = {t:sign,c:0,var[k]:0,var[k+1]:0,var[j]:u*var[j+1],a[1]:2*w*b}
            assert X.xreplace(sub).to_DM().rank()==6 and eq.xreplace(sub).expand()==0
        src.append(f"ideal K=std(J+{expr}+ideal({b}*h-1,t-({sign}),{var[1]},{var[3]}));")
        src.append(f"size(reduce(ideal({var[0]},{var[2]}),K));kill K;")
        checks.append(0)
    run(src,checks)


def test():
    assert __debug__
    L,F,G = pencil()
    for i in corners:
        corner_test(L,F,G,i)
    individual(L)
    adjacent(L)
    one_side(L,F,G,True)
    one_side(L,F,G,False)
    entries = []
    for R in blocks(keep(L,middle)):
        assert len(set(R))==1
        entries.append(R[0])
    x,y,z = a[1],2*a[9]/t,2*a[12]
    assert entries==[x-y-z,y,x-z,-z/t,y,-x+y,z/t,x]
    print("PASS: rank at most six over all nonzero ratios")


if __name__=="__main__":
    test()
