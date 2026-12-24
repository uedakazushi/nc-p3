"""Checks for papers/elliptic-equivalences.tex. Run Python 3 with sympy + python-flint."""
from itertools import combinations, product
from pathlib import Path
import sys
import sympy as s

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "computations"))
import verify_negative_component_point_graph as frame


def quotient():
    Z, x, u, v = s.symbols("Z x u v")
    B = -(1 + 2*x)/(2 + Z*x)
    J = 1/(Z*x)
    BJ = s.cancel(B.subs(x, J))
    assert s.cancel(BJ - J.subs(x, B)) == 0
    elements = (x, B, J, BJ)
    I = s.cancel(sum(elements))
    assert max(s.degree(t, x) for t in I.as_numer_denom()) == 4
    ip, im = x+B-J-BJ, x-B+J-BJ
    assert s.cancel(ip) and s.cancel(im)
    for g, sign in ((B, 1), (J, -1)):
        dg = s.diff(g, x)
        assert s.cancel(g.subs(x, g) - x) == 0
        for f, e in ((I, 1), (ip, sign), (im, -sign)):
            assert s.cancel(f.subs(x, g) - e*f) == 0
        assert s.cancel(s.diff(I, x).subs(x, g)*dg-s.diff(I, x)) == 0
        for form, chi in ((u+v, sign), (u-v, -sign)):
            assert s.expand(form.xreplace({u: sign*dg*v, v: sign*dg*u}) - chi*dg*form) == 0
    print("V4 orbit sum degree 4, two characters and derivative multipliers: OK")


def graph(right):
    # Compare both projective ideals on each chart; independent of Singular.
    E, Xs = frame.evaluation(), frame.x
    if right:
        E = s.Matrix.vstack(*[(E.row(i).jacobian(Xs).T*s.Matrix(Xs)).T for i in range(6)])
    X, Y, Z, T = Xs
    H1, H2 = frame.quadrics(right)
    minors = [E.extract(I, range(4)).det(method='domain-ge')
              for I in combinations(range(6), 4)]
    field = s.QQ.frac_field(frame.a,frame.b,frame.c,frame.d,frame.z)
    lo = [Z, T, X**2-(frame.z if right else 1)*Y**2]
    hi = [X, Y, Z**2-(1 if right else frame.z)*T**2]
    for gens in ([H1, H2], lo, hi):
        G = s.groebner(gens, *Xs, domain=field)
        assert all(G.reduce(f)[1]==0 for f in minors)
    # The elliptic curve and the two pairs are disjoint at the sample.
    # The product of their ideals equals their intersection locally.
    ev = E.subs(frame.sample)
    small = [ev.extract(I,J).det() for I in combinations(range(6),3)
             for J in combinations(range(4),3)]
    for t in Xs:
        ys = [a for a in Xs if a != t]
        def gb(polys):
            return s.groebner([p.subs(frame.sample).subs(t,1) for p in polys],
                              *ys, order="grevlex", domain=s.QQ)
        G = gb(minors)
        for p,q,r in product([H1,H2],lo,hi):
            assert G.reduce(s.expand((p*q*r).subs(frame.sample).subs(t,1)))[1] == 0
        assert gb(small).reduce(s.Integer(1))[1] == 0
        for gens in (lo,hi):
            assert gb(gens+[H1,H2]).reduce(s.Integer(1))[1] == 0
    print("right" if right else "left", "generic inclusion, four charts, rank and disjointness: OK")


def two_pencils():
    # Populate the thin part of a tensor using just the two transpositions.
    u,v,up,vp,w,t,wp,tp = s.symbols("u v up vp w t wp tp")
    a, b = (u,-v,up,-vp), (w,-t,wp,-tp)
    W = {}
    for i,k in product(range(4), repeat=2):
        j,l = i^2, k^3
        for ii,kk in ((i,k),(k,i)):
            for jj,ll in ((j,l),(l,j)):
                key = ii,jj,kk,ll
                assert W.setdefault(key, a[i]*b[k]) == a[i]*b[k]
    def corner(r,c):
        return s.Matrix(2,2,lambda i,k: W[i+r,i+r,k+c,(k+c)^1])
    U,V = corner(0,2),corner(2,0)
    assert U.det() == -V.det() == up*vp*w*t-u*v*wp*tp
    x,y = s.symbols("x:4"),s.symbols("y:4")
    d,e = (s.Matrix([x[i]*y[i^j] for i in range(4)]) for j in (0,1))
    F,FB = u*x[0]*y[2]+v*x[1]*y[3],up*x[2]*y[0]+vp*x[3]*y[1]
    G,GB = w*x[0]*y[3]+t*x[1]*y[2],wp*x[2]*y[1]+tp*x[3]*y[0]
    cross = d[:2,:].T*U*e[2:,:] - d[2:,:].T*V*e[:2,:]
    assert s.expand(cross[0] - FB*G + F*GB) == 0
    # Equal polarizations: test the two repeated columns and determinant.
    same = {up:-u,vp:-v,wp:-t,tp:-w}
    S,R = s.Matrix([-u*w,v*t]),s.Matrix([-u*t,v*w])
    assert U.xreplace(same) == S.row_join(-S)
    assert V.xreplace(same) == R.row_join(-R)
    T = s.Matrix(2,2,s.symbols("T:4"))
    det = (T*S).row_join(R).det()
    assert det.subs(u,0) == T[0,1]*v**2*t*w
    # The pencil of squares specializes the forbidden pairs to det = 0.
    roots = {u:x[1]*x[3],v:-x[0]*x[2],w:x[1]*x[2],t:-x[0]*x[3]}
    A,B = s.Matrix([x[0]**2,x[1]**2]),s.Matrix([x[2]**2,x[3]**2])
    J = s.Matrix([[0,-1],[1,0]])
    assert S.xreplace(roots) == x[2]*x[3]*J*A
    assert R.xreplace(roots) == -x[0]*x[1]*J*B
    assert s.expand(det.xreplace(roots) +
                    s.prod(x)*(A+T.T*B).T.dot(J*A)) == 0
    z,h = s.symbols("z h")
    H = s.Matrix([[z+h,-2*z*h],[2,-z-h]])/(z-h)
    for m,eps in ((z,1),(h,-1)):
        assert ((H-eps*s.eye(2))*s.Matrix([m,1])).applyfunc(s.cancel) == s.zeros(2,1)
    X,Y,Z = H[0,0],H[0,1],H[1,0]
    assert s.cancel(Y**2*Z**2-(1-X**2)**2) == 0
    print("thick blocks, two pencils, both determinants and affine quotient: OK")


def nodal_quotient():
    D,p,r,h = s.symbols("D p r h")
    P,Y = p*r, p**2 + D*r**2
    shift = {p:h*r, r:p/h, D:h**2}
    inverse = {D:1/D, p:r, r:p}
    z,j = (D+1)/(D-1),Y/(D-1)
    A,B,C = z**2,z*j,j**2
    for f in (P,A,B,C):
        assert s.cancel(f.xreplace(shift) - f.subs(D,h**2)) == 0
        assert s.cancel(f.xreplace(inverse) - f) == 0
    delta = s.prod((p+i)**2 - D*(r+i)**2 for i in (1,-1))
    assert s.cancel(delta/(D-1)**2 - (C-2*B+A-(A-1)*(P-1)**2)) == 0
    assert s.cancel((p**2-D*r**2)**2/(D-1)**2 - (C-(A-1)*P**2)) == 0
    print("nodal inversion, shift, period and collision equations: OK")


def tate_frame():
    """Exact Laurent coefficients, the central 6-plane and four low orders."""
    d, p, r, a = s.symbols("d p r a", nonzero=True)
    D = d**2
    n = s.symbols("n", integer=True)
    for i in range(4):
        def val(h, j):
            return 2*h*(h-1)+h*j
        assert s.expand(val(n,i)+4*n+i-val(n+1,i)) == 0
        j = (i+1) % 4
        # In a_0^(4)=Q coordinates. Translation by a_0, then by a_0^2.
        assert s.expand(4*val(n,i)+4*n+i-4*val(n+(i+1)//4,j)-i) == 0
        assert s.expand(2*val(n,i)+4*n+i-2*val(n+(i+2)//4,(i+2)%4)-(0,1,2,1)[i]) == 0
        assert s.expand(val(n,i)-val(int(i==0)-n,(-i)%4)) == 0
    # We store the first eight t-coefficients of the sixteen ordered products.
    # n>=3 and n<=-2 have Q-valuation at least 6, for i=0,...,3.
    order = 3
    mult = [s.zeros(8,16) for _ in range(order+1)]
    for i,j,h,k in product(range(4),range(4),range(-1,3),range(-1,3)):
        t = i+j+4*(h+k)
        power = val(h,i)+val(k,j)
        if 0 <= t < 8 and power <= order:
            mult[power][t,4*i+j] += D**k
    # Odd-indexed rows and even-indexed rows have full rank at the node.
    assert mult[0].extract([1,3,5,7],[4,9,12,14]).det() != 0
    even = [0,2,4,6]
    dep = [0,5,10,15]
    free = [2,8,7,13]
    mats = [M.extract(even,dep) for M in mult]
    inv = mats[0].inv()
    lifts = []
    for k in range(order+1):
        rhs = mult[k].extract(even,free)
        for j in range(1,k+1):
            rhs += mats[j]*lifts[k-j].extract(dep,range(4))
        val_k = s.zeros(16,4)
        for i,pos in enumerate(dep):
            val_k[pos,:] = (-inv*rhs).row(i).applyfunc(s.cancel)
        if k == 0:
            for i,pos in enumerate(free):
                val_k[pos,i] = 1
        lifts.append(val_k)
        check = sum((mult[j]*lifts[k-j] for j in range(k+1)),s.zeros(8,4))
        assert check.applyfunc(s.cancel) == s.zeros(8,4)
    # Evaluate the six rows independently of the basis chosen by elimination.
    b,c = D*p,D*r
    rows = [
        {1:1,4:-1,14:D-1},
        {2:1,7:b/D-c,8:-1,10:c*(1-1/D),13:(c-b)/D,15:D-1},
        {3:1,9:(1-D)/D,12:-1/D},
        {5:1,7:-c,8:-1,10:c+b/D,13:-b/D,15:D},
        {6:1,9:-1}, {11:1,14:-1}]
    R = s.Matrix(16,6,lambda i,j: rows[j].get(i,0))
    assert (mult[0]*R).applyfunc(s.cancel) == s.zeros(8,6)
    assert R.extract([1,2,3,5,6,11],range(6)) == s.eye(6)
    P = R.extract(free,[1,3])
    assert P[:2,:].det() != 0
    assert (P[2:,:]-s.Matrix([[p,D*r],[r,p]])*P[:2,:]).applyfunc(s.cancel) == s.zeros(2)
    # Compute the determinant pencil as a polynomial in m^2 at each order.
    def calc(sign):
        l = sign/d
        v0,v1 = s.Matrix([1,l,0,0]),s.Matrix([0,0,1,l])
        z = s.symbols("z")
        entries = [(L*(v0+z*v1)).reshape(4,4) for L in lifts]
        ans = []
        for k in range(order+1):
            pair = []
            for i in (0,1):
                pol = s.cancel(sum(entries[j][i,i]*entries[k-j][i+2,i+2]
                                   -entries[j][i,i+2]*entries[k-j][i+2,i]
                                   for j in range(k+1)))
                pol = s.Poly(pol, z)
                assert pol.degree() <= 2 and pol.nth(1) == 0
                pair.append((pol.nth(0),pol.nth(2)*d))
            ans.append(s.Matrix(pair))
        return ans
    plus,minus = calc(1),calc(-1)
    J = s.Matrix([[0,1],[-1,0]])
    dets = [sum((plus[i].T*J*minus[k-i] for i in range(k+1)),s.zeros(2)).applyfunc(s.cancel)
            for k in range(order+1)]
    assert (d*dets[0]-s.Matrix([[-4,-1],[1,0]])).applyfunc(s.cancel) == s.zeros(2)
    for k,F in enumerate(dets):
        assert s.cancel(F[0,1]+F[1,0]) == 0
        if k:
            assert s.cancel(F[1,1]+dets[k-1][0,0]) == 0
    # Divide the constant coefficient by the coefficient of xi to obtain kappa.
    kappa = []
    for i in range(order+1):
        kappa.append(s.cancel((-dets[i][0,0]-sum(kappa[j]*dets[i-j][1,0]
                                                for j in range(i)))/dets[0][1,0]))
    assert kappa == [4,-16,56,-160]
    for i in range(order+1):
        one = int(i==0)
        assert plus[i].subs(d,1) == s.Matrix([[-one,kappa[i-1] if i else 0],[kappa[i],-one]])
        assert minus[i].subs(d,1) == one*s.eye(2)
    for l in (1/d,-1/d):
        v = s.Matrix([1,l,p+D*r*l,r+p*l])
        assert s.cancel(v[3]-l*v[2]) == 0
        # Apply inversion / shift / translation, then compare the slope.
        inv = s.Matrix([v[0],D*v[1],v[3],v[2]])
        assert (inv[2:,:]-s.Matrix([[r,p/D],[p,r]])*inv[:2,:]).applyfunc(s.cancel) == s.zeros(2,1)
        assert s.cancel((v[2]/(d*v[1]))-(d*r+d*p*l)) == 0
        assert s.cancel((a**2*v[0])/(a**4*v[3])-1/(a**2*l*v[2])) == 0
    print("Tate basis, nodal six relations, determinant modulo Q^4, slopes: OK")


def relative_surface():
    x,y,Q,k,p,r,d = s.symbols("x y Q k p r d")
    F = x-y-k*(1-Q*x*y)
    R,S,Z = (1-Q*x*y)/F,(x+y)/F,(1+Q*x*y)/F
    N,W = S**2,S*Z
    assert s.cancel(W**2-N*(R**2+Q*(N-(1+k*R)**2))) == 0
    for var in (R,N,W):
        assert s.cancel(var.xreplace({x:1/(Q*x), y:1/(Q*y)})-var) == 0
    change = {x:-y,y:-x}
    for var,sgn in ((R,1),(N,1),(W,-1)):
        assert s.cancel(var.xreplace(change)-sgn*var) == 0
    node = {Q:0,k:4,x:(p+d*r)**2/d,y:(p-d*r)**2/d}
    R0 = 1/(4*(p*r-1))
    assert s.cancel(R.xreplace(node)-R0) == 0
    assert s.cancel(W.xreplace(node)-2*(p**2+d**2*r**2)*R0**2/d) == 0
    a = s.symbols("a")
    lam = ((1-a)/(1+a))**2
    j = 256*(1-lam+lam**2)**3/(lam**2*(1-lam)**2)
    assert s.cancel(j-16*(1+14*a**2+a**4)**3/(a**2*(1-a**2)**4)) == 0
    print("relative hypersurface, two descents, nodal coordinates, j: OK")



def digon_tangent():
    """Two exact symbolic ranks, using only pivots invertible on the stated open."""
    from functools import lru_cache
    from verify_nodal_quartic_orbits import frame as nodal
    q, u, v, D, p, r = s.symbols("q u v D p r")
    kr = s.kronecker_product

    @lru_cache(None)
    def unit(f, exceptional):
        # Expression already factored over QQ. Powers with negative exponents
        # are allowed only for units. D=-1 is excluded only in the first test.
        if f.is_number:
            return f != 0
        if f.is_Mul:
            return all(unit(g, exceptional) for g in f.args)
        if f.is_Pow:
            return f.exp.is_integer and unit(f.base, exceptional)
        return f in (D,D-1,q,q-1,q+1,q*q+1,u*v-1) or (exceptional and f == q**4+1)

    @lru_cache(None)
    def factor(f):
        return s.factor(f)

    def eliminate(M, exceptional):
        # Each step divides only by a unit. The product of pivots equals a
        # specified minor in pivot order. No random or numerical evaluation.
        T = {ij:factor(f) for ij,f in M.todok().items()}
        count, det = 0, s.S.One
        while T:
            rows, cols = [{} for _ in range(M.rows)], [{} for _ in range(M.cols)]
            for (i,j),z in T.items():
                rows[i][j] = cols[j][i] = z
            options = [((len(rows[i])-1)*(len(cols[j])-1)+4*int(not z.is_number),i,j)
                       for (i,j),z in T.items() if unit(z,exceptional)]
            assert options, (count, list(T.items())[:4])
            _,i,j = min(options)
            count += 1
            a = T[i,j]
            det *= a
            for k,x in cols[j].items():
                if k == i:
                    continue
                for l,y in rows[i].items():
                    if l == j:
                        continue
                    b = factor(T.get((k,l),0)-x*y/a)
                    if b:
                        T[k,l] = b
                    else:
                        T.pop((k,l),None)
            for k in cols[j]:
                T.pop((k,j))
            for l in rows[i]:
                T.pop((i,l),None)
        return count, s.factor(det)

    # The four displayed frames in sections/nodal_digon_limits.tex.
    annihilator = []
    for j in range(4):
        m,n = (u,v) if j%2 == 0 else (v,u)
        a = 1 if j < 3 else -1
        rows = [{1:a,4:-q}, {2:1,5:-a*q,15:-a/q,7:-a*m,13:-a*n},
                {3:a,12:-1/q}, {8:1,5:-a/q,15:-a*q,7:-a*n,13:-a*m},
                {9:a,6:-1/q}, {11:a,14:-q}]
        R = s.Matrix(6,16,lambda i,k: rows[i].get(k,0))
        # Use the exact same column choice at every allowed specialization.
        pivots = [1,2,3,5,6,11]
        assert unit(factor(R[:,pivots].det()),False)
        S = R[:,pivots].inv()*R
        K = s.eye(16)
        for i,k in enumerate(pivots):
            K[k,:] -= S[i,:]
        K = K[:,[k for k in range(16) if k not in pivots]]
        assert (R*K).applyfunc(s.cancel) == s.zeros(6,10)
        annihilator.append(K.T)
    L0,L1,L2,L3 = annihilator
    M = kr(L0,L2).col_join(kr(L1,L3)[:,[4*(i%64)+i//64 for i in range(256)]])
    count,det = eliminate(M,True)
    print("two cut differentials:",count,det,flush=True)
    assert count == 191
    assert s.cancel(det+2*q**16*(q**4-1)*(q**4+1)**17*(u*v-1)**2) == 0

    # Normalized six relations on the node and their low weight part.
    A = nodal(D,D*p,D*r)
    w = [0,1,2,1]
    wt = [w[i]+w[j] for i,j in product(range(4),repeat=2)]
    B = A.copy()
    for i,k in enumerate(pivots):
        for j in range(16):
            if wt[j] != wt[k]:
                assert not A[i,j] or wt[j] == wt[k]+2
                B[i,j] = 0
    def exchange(y):
        return s.Matrix([[0,0,1,0],[0,0,0,1],[1/y,0,0,0],[0,1/y,0,0]])
    H = kr(exchange(s.S.One),exchange(D))
    T = (B*H)[:,pivots]
    assert unit(factor(T.det()),False)
    assert (B*H-T*B).applyfunc(s.cancel) == s.zeros(6,16)
    X = [B.diff(z) for z in (D,p,r)] + [A-B,T.inv()*(A-B)*H]
    for i,j in product(range(4),repeat=2):
        U = s.zeros(4)
        U[i,j] = 1
        X.extend([B*kr(U,s.eye(4)),B*kr(s.eye(4),U)])
    # Project each variation to Hom(B,C^16/B) using the pivot columns.
    rest = [j for j in range(16) if j not in pivots]
    G = s.Matrix.vstack(*[(V-V[:,pivots]*B)[:,rest].reshape(1,60) for V in X])
    count,det = eliminate(G,False)
    print("edge orbits and five parameters:",count,det,flush=True)
    assert count == 34
    assert s.cancel(det+8*(D-1)**6/D**5) == 0


def infinity_node():
    """The tangent-three node, including the two exceptional parameter values."""
    from verify_nodal_quartic_orbits import cut
    a,M = s.symbols("a M")
    D = a**2
    C = cut(0,D/2,-a/2,D*M,D)
    Y = s.Matrix(16,16,lambda i,j:C[4*(j%4)+i//4,4*(i%4)+j//4])
    rows = [
        {1:1,4:-1,14:D-1},
        {2:1,5:-1-1/a,8:1/a,15:-1-a,7:M,13:M/a,10:-(1+1/a)*M},
        {3:1,9:1/D-1,12:-1/D},
        {7:1,13:-1/a,10:1/a-1},
        {6:1,9:-1}, {11:1,14:-1}]
    E = s.Matrix(6,16,lambda i,j: rows[i].get(j,0))
    J = [1,2,3,7,6,11]
    F = E.copy()
    for i,j in product(range(6),range(16)):
        if E[i,j]:
            k = sum(divmod(j,4))-sum(divmod(J[i],4))
            assert k%2 == 0
            F[i,j] *= a**(k//2)
    for V,X,e in ((E,C,16),(F,Y,6)):
        assert V[:,J].det() == 1
        assert s.cancel(X[J,J].det(method="domain-ge")+a**e/64) == 0
        assert (X-V.T*V[:,J].T.inv()*X[J,:]).applyfunc(s.cancel).is_zero_matrix
    triple = s.kronecker_product(E,s.eye(4)).col_join(s.kronecker_product(s.eye(4),F))
    for parity,det in enumerate([a**(-4),(a+1)/a]):
        cols = [j for j in range(64) if (j%4+(j//4)%4+j//16)%2 == parity]
        A = triple[:,cols]
        A = A[[j for j in range(48) if not A[j,:].is_zero_matrix],:]
        assert A.shape == (24,32)
        B = A.subs({a:2,M:3})
        r,c = B.T.rref()[1],B.rref()[1]
        assert len(r) == len(c) == 22
        assert s.cancel(A.extract(r,c).det(method="domain-ge")-det) == 0
    print("infinite slope: two principal minors and both triple minors: OK")


def cycle_cut():
    """Start from the nodal formula, take the two weighted limits as in the paper."""
    from verify_nodal_quartic_orbits import cut
    from itertools import permutations
    q,u,v,t = s.symbols("q u v t",nonzero=True)
    D = q**4
    b,c = -u*q**5/t**2,-v*q**3/t**2
    X = cut(1,b,c,b*b/D-c*c,D)
    words = list(product(range(4),repeat=4))
    J = [1,2,3,8,6,11]
    T = {}
    for w,z in zip(words,X.flat()):
        weight = sum((0,1,2,1)[i] for i in w)
        if weight < 4:
            assert not z
        if weight != 4:
            continue
        z = s.cancel(-q**(4-sum(j*i for j,i in enumerate(w)))*z*t**sum(i%2 for i in w))
        assert not s.denom(z).has(t)
        if z.subs(t,0):
            T[w] = s.factor(z.subs(t,0))
    extra = {(0,2,0,2):-1,(2,0,2,0):1,(1,3,1,3):v*v-u*u,(3,1,3,1):u*u-v*v}
    assert set(T) == set(permutations(range(4))) | set(extra)
    for w,g in extra.items():
        assert s.cancel(T[w]-g) == 0
    for w in permutations(range(4)):
        assert any(s.cancel(T[w]/z) in (1,-1) for z in
                   [p*q**i for p in (u,v) for i in range(-8,9)])
    for j in range(4):
        M = s.Matrix(16,16,[T.get(w[4-j:]+w[:4-j],0) for w in words])
        assert s.cancel(M[J,J].det(method="domain-ge")-(-1)**(j+1)*u*u*v*v/q**2) == 0
        m,n = (v,u) if j%2 else (u,v)
        f = -1 if j == 3 else 1
        rows = [{1:f,4:-q},{2:1,7:-f*m,13:-f*n},{3:f,12:-1/q},
                {8:1,7:-f*n,13:-f*m},{9:f,6:-1/q},{11:f,14:-q}]
        A = s.Matrix(6,16,lambda i,k:rows[i].get(k,0))
        assert (M-A.T*A[:,J].T.inv()*M[J,:]).applyfunc(s.cancel).is_zero_matrix
    from verify_split_repeated_surface import surface
    f,g,i = (t*t-1)/(2*t),(t*t+1)/(2*t),s.I
    R = surface(t,-i/q**2)
    Xp = s.Matrix([[1/f,i*g/f**2,-i*t*g/(q*f**3),-i*t*g/(q**2*f**3)],
                   [-i*q*f**2/g,i*q**2*f,i,1],
                   [i*f/(t*g),i/t,-i*q,1],[-i*f/(q*g),1,1,1]])
    assert set(R) == set(T)
    for w in R:
        scalar = s.prod(Xp[j,k] for j,k in enumerate(w))
        assert s.cancel(R[w]*scalar-T[w].subs({u:1,v:i/f})) == 0
    print("weighted cycle: 28 coefficients, four cuts and relations: OK")


def boundary_fibers():
    """Support orbits, the torus invariants and the nodal and quantum charts."""
    def orbits(V,gens):
        todo = set(V)
        reps = []
        while todo:
            r = min(todo)
            reps.append(r)
            frontier = [r]
            while frontier:
                p = frontier.pop()
                if p in todo:
                    todo.remove(p)
                    frontier.extend(g(*p) for g in gens)
        return reps
    axes = list(product([-1,0,1],repeat=2))
    neg = lambda a,b:(-a,-b)
    rot = lambda a,b:(-b,a)
    swap = lambda a,b:(b,a)
    assert [len(orbits(axes,g)) for g in ((neg,),(rot,),(neg,swap),(rot,swap))] == [5,3,4,3]
    def reverse(a):
        return (a&1)*4+(a&2)+(a>>2)
    both = lambda a,b:(reverse(a),reverse(b))
    supp = [(a,b) for a,b in product(range(8),repeat=2)
            if a in (0,1,4) or b in (0,1,4)]
    assert len(supp) == 39
    for g,num,full in [((both,),23,4),((both,swap),13,2)]:
        reps = orbits(supp,g)
        assert len(reps) == num and sum(7 in p for p in reps) == full
    A,B,C,H,l,n,d,k = s.symbols("A B C H l n d k")
    U,V = A*B,C*H
    Q = U*V
    x,y,z = d*U*n**2,V*l**2/d,l**2*n**2
    assert s.expand(x*y-Q*z) == 0
    L = 1/(z-1-k*(x-y))
    R,S,Z = L*(x-y),L*(1+z),L*(x+y)
    assert s.cancel(Z**2-R**2-Q*(S**2-(1+k*R)**2)) == 0
    b0,b1,b2,b3 = s.symbols("b:4")
    tau = b1*b3/(b0*b2)
    weights = {A:b1**2/(b0*b2), B:b3**2/(b0*b2), C:b2**2/(b1*b3),
               H:b0**2/(b1*b3), l:tau, n:1/tau}
    for m in [U*n**2,V*l**2,n*l,Q]:
        assert s.cancel(m.subs(weights)-1) == 0
    print("cycle and quantum fibers: 5/3/4/3; 19+4 and 11+2; both charts: OK")


def collision_and_gram():
    """Polarization collision, rank-one quotient and lifting with prescribed Gram."""
    q, k, xi, eta = s.symbols("Q k xi eta")
    a, b = (q*k*xi-1)*eta, k-xi
    F = xi-eta-k*(1-q*xi*eta)
    assert s.expand(a-b-F) == 0
    T = ((xi+eta-k*(1+q*xi*eta))/F)**2
    assert s.cancel(2*(T+1)/(T-1)-a/b-b/a) == 0
    # Change of variables on the double cover at a smooth quadric.
    U,V,h = s.symbols("U V h")
    G = (h**2-1)/4
    def cover(u,v,z):
        f = 1-k*(u-v*G)
        return u*v,(u-v*G)/f,(u+v*G)/f,z/f
    Q,R,Z,S = cover(U,V,h)
    assert all(s.cancel(x-y)==0 for x,y in zip(cover(-V*G,-U/G,-h),(Q,R,-Z,-S)))
    assert s.cancel(Z**2-R**2-Q*(S**2-(1+k*R)**2)) == 0
    # The four infinitesimal shears have simple obstruction at q^4=1.
    z = s.symbols("z")
    for d in (1,-1):
        C = s.Matrix([[z**d,-z**(-d)],[z**(-d),-z**d]])
        assert C.subs(z,1).rank()==1 and s.diff(C.det(),z).subs(z,1)==-4*d
    # Sym^2 U / determinant and sl_2 have the same action.
    A,B,C,r,u,v,w,z = s.symbols("A B C r u v w z")
    P=s.Matrix([[u,v],[w,z]])
    H=s.Matrix([[A,B/2],[B/2,C]])
    J=s.Matrix([[0,-1],[1,0]])
    f=H*J
    p=s.Matrix([[0,0],[r,0]])
    assert (P*H*P.T*J-P*f*P.adjugate()).applyfunc(s.expand)==s.zeros(2)
    assert s.expand((p+f).det()-p.det()-f.det()-r*A)==0
    assert s.expand(4*f.det()-4*A*C+B**2)==0
    a,b,c,t = s.symbols("a b c t")
    L = s.Matrix([[1,t],[a/2,b-t*a/2],[0,s.sqrt(c-2*t*b+t**2*a)]])
    B0=s.Matrix([[0,1,0],[1,0,0],[0,0,1]])
    assert (L.T*B0*L-s.Matrix([[a,b],[b,c]])).applyfunc(s.expand)==s.zeros(2)
    # The four invariant monomials (eta^2,zeta)^t (Y^2,XZ).
    powers = s.Matrix([[2,2,0,0],[0,0,1,1],[2,0,2,0],[0,1,0,1]])
    assert powers.rank()==3 and powers*s.Matrix([1,-1,-1,1])==s.zeros(4,1)
    assert s.Matrix([[1,2,-1,-2]])*powers==s.zeros(1,4)
    for i,j,k,m in product(range(1,5),repeat=4):
        # Input orders of eta, zeta, Y and XZ; twice the bounds are integral.
        low,high = max(-2*i,-j),min(2*k,m)
        assert low<high
        gram=(2*i+low,j+low)
        ends=(2*k-high,m-high)
        assert min(gram)==min(ends)==0
        val=[2*i+2*k,2*i+m,j+2*k,j+m]
        assert min(val)==high-low
        assert [v-min(val) for v in val]==[a+b for a in gram for b in ends]
        for r2 in (low,s.Rational(low+high,2),high):
            assert min(2*i+r2,j+r2,2*k-r2,m-r2)>=0
            assert (min(2*i+r2,j+r2)==0)==(r2==low)
            assert (min(2*k-r2,m-r2)==0)==(r2==high)
    # Vertical degree recurrence and the cokernel of the n-gon intersection form.
    assert [sum((-1)**j*s.binomial(4,j) for j in range(i+1))
            for i in range(4)]==[1,-3,3,-1]
    for n in range(3,25):
        for i in range(n):
            assert ((i-1)%n-2*i+(i+1)%n)%n==0
        for m in range(1,n):
            assert (n-m)%n!=0
    print("collision, sl2, Gram lifts, 256 valuation patterns and n-gons: OK")


def isolated():
    z = frame.z
    E = frame.evaluation().subs(frame.sample).applyfunc(s.expand)
    # Exact ranks in Q(sqrt(3)) at the same sample as the chart test.
    r = s.sqrt(frame.sample[z])
    points = [((1,i,0,0), (0,0,-i,1)) for i in (-1,1)]
    points += [((0,0,i*r,1), (-i*r,1,0,0)) for i in (-1,1)]
    for (p,y),(q,_) in product(points, repeat=2):
        A = E.subs(dict(zip(frame.x, q)))
        assert E.subs(dict(zip(frame.x, p))) * s.Matrix(y) == s.zeros(6,1)
        D = (E*s.Matrix(y)).jacobian(frame.x).row_join(A)
        assert D.rank()==5+(p==q)
    print("isolated mixed evaluation ranks over Q(sqrt(3)): 4 x 6, 12 x 5")


if __name__ == "__main__":
    assert __debug__
    quotient()
    two_pencils()
    nodal_quotient()
    tate_frame()
    relative_surface()
    digon_tangent()
    infinity_node()
    cycle_cut()
    boundary_fibers()
    collision_and_gram()
    isolated()
    for side in (False, True):
        graph(side)
