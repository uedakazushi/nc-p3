"""The two pivot charts, conjugate under i -> -i. No external input."""
from itertools import product, combinations, combinations_with_replacement
import sympy as s

I = s.I
a,b,h = s.symbols('a b h')
L,M,N = s.symbols('L M N')
samples = '0002 0012 0021 0102 0112 0121 0211 1112'.split()
V = s.Matrix([s.Symbol('w'+word) for word in samples])
A,B,C,D,E,F,G,H = V
q,r,y = s.symbols('w0001 w0011 w0111')
pairs = '20 21 22 02 12 00 01 10 11'.split()


def entries():
    table = {}
    for tup in product('012', repeat=4):
        word = ''.join(tup)
        if word in table or word[:2] == word[2:]:
            continue
        v = s.Symbol('w'+word)
        for _ in range(4):
            table[word] = v
            v *= -I
            word = word[-1]+word[:-1]
    return table


W = entries()
cut = s.Matrix([[W.get(u+v,0) for v in pairs] for u in pairs])
assert cut == -cut.T and len(cut.free_symbols) == 18


def shift(word):
    return sum(v * (a,b)[int(word[j])] for u,v in W.items() for j in range(4)
               if u[j] == '2' and word[j] != '2'
               and u[:j]+u[j+1:] == word[:j]+word[j+1:])


def residual(data, pivot):
    R = cut.subs(data)
    return (R-R[:,pivot]*R[pivot,pivot].inv()*R[pivot,:]).applyfunc(s.expand)


def zero(values):
    assert all(s.cancel(v) == 0 for v in values), values


def wedge(R, p):
    return s.Matrix([p[i]*R[j,k]-p[j]*R[i,k]+p[k]*R[i,j]
                     for i,j,k in combinations(range(4),3)])


def pure():
    R = cut[5:,5:]
    zero(wedge(R,[0,a,b,0])-s.Matrix([(b-I*a)*q,-a*r,-b*r,-(b+I*a)*y]))
    zero(wedge(R,[1,0,0,b])-s.Matrix([I*r,y+b*q,I*(b*q-y),I*b*r]))


def quadratic():
    data = dict(w0222=0,w1222=0,w0212=1)
    R = residual(data,[0,1])
    U = -R[2,5:]
    zero([R[3,4]-1-I*U.reshape(2,2).det()])
    for off,extra in [(False,dict(w0022=1,w1122=I,w0122=0,w0221=0)),
                      (True,dict(w0022=0,w1122=0,w0122=h,w0221=1/h))]:
        T = R.subs(extra)
        p = U.subs(extra)
        i = int(off)
        cols = T[3:5,5:]
        eq = (cols-cols[:,i]*p/p[i]).applyfunc(s.factor)
        S = s.Matrix([shift(w) for w in samples]).subs(data).subs(extra)
        zero(eq.subs(dict(zip(V,S))))
        if not off:
            assert eq.reshape(8,1).jacobian(V).rank() == 6
            assert S.jacobian([a,b]).rank() == 2
            zero(T[5:,5:].subs(dict.fromkeys(V,0))-cut[5:,5:])
        else:
            zero([eq[0,0]+A*(h+1)/h,eq[1,3]-I*H*(h+I),
                  eq[1,0]-h*C+B,eq[0,3]-G+E/h])
            zero([eq[0,2].subs(B,h*C)*I*h**2-((1-h**2)*C+(1-I*h)*D),
                  eq[1,2].subs(E,h*G)*I*h-((1+h**2)*G-(1+h)*F)])
            zero(S-s.Matrix([0,(1-I*h)*a,(1/h-I)*a,(h-1/h)*a,
                             (h+1)*b,(h+1/h)*b,(1+1/h)*b,0]))
            assert s.gcd(1-h**2,1-I*h) == 1 and s.gcd(1+h**2,1+h) == 1
            for remaining in (A,H):
                zero(T[5:,5:].subs({u:0 for u in V if u != remaining})-cut[5:,5:])


def cubic():
    data = dict(w0222=1,w1222=0)
    zero([shift('0022').subs(data)-(1-I)*a,shift('0212').subs(data)-b])
    R = residual(dict(data,w0022=0,w0212=0),[0,2])
    p = -cut[2,5:].subs(dict(w0022=0))
    zero([p[0],R[1,3]+I*p[2],R[1,4]+I*p[3],R[3,4]+p[1]])
    R = R.subs(dict(w0221=0,w0122=0,w1122=0))
    zero(R[5:,5:]-cut[5:,5:])
    zero(R[[1,4,3],5:]-s.Matrix([[-C,-F,I*G,-I*H],[-B,-E,I*F,-H],
                                  [-2*A,-B-D,I*C-D,-E+G]]))
    for c in (I,-I):
        v = s.Matrix([0,0,0,0,I/c,-1,-I*c,0])
        rows = R[[1,4,3],5:].subs(dict(zip(V,v)))
        zero(rows-s.Matrix([1,-I/c,0])*s.Matrix([[0,1,c,0]]))
    v = s.Matrix([0,I,-1,-I,0,0,0,I])
    rows = R[[1,4,3],5:].subs(dict(zip(V,v)))
    zero(rows-s.Matrix([1,-I,0])*s.Matrix([[1,0,0,1]]))


def opposites():
    words = '0222 0021 0102 0012 1112 0033 1133 0303 0313 1313'.split()
    weights = (1,1,-1,I)
    T = {}
    for word,value in zip(words,(1,-1,-I,I,I,1,1,L,M,N)):
        for _ in range(4):
            assert T.get(word,value) == value
            T[word] = value
            value *= I if word[-1] == '3' else -I
            word = word[-1]+word[:-1]
    def entry(u):
        return T.get(u,0)*weights[int(u[2])]*weights[int(u[3])]
    for a,b,c,d in product('0123',repeat=4):
        old = entry(a+b+c+d)
        zero([old-entry(c+b+a+d),old-entry(a+d+c+b)])

    fibre(T)


def fibre(T):
    """Opposite cut with independent symmetric entries, N=-L on the conic."""
    labels = [''.join(q) for q in combinations_with_replacement('0123',2)]
    D0 = (1,1,-1,I)
    T = {w:s.sympify(v).subs(N,-L) for w,v in T.items()}
    def diag(table, even, odd):
        return {w:v*s.prod((even,odd)[k%2][int(a)] for k,a in enumerate(w))
                for w,v in table.items()}
    Wb = {w:v*D0[int(w[2])]*D0[int(w[3])] for w,v in T.items()}
    K = s.Matrix([[Wb.get(a+b+c+d,0) for b,d in labels] for a,c in labels])
    identity = s.eye(10)
    for B in [K,K.T]:
        zero(B*(identity[:,0]+identity[:,4]))
        zero(B[:,8])
        zero(B.subs(M,0)*(identity[:,7]-identity[:,1]))
        zero(B.subs(M,0)*(identity[:,9]-L*identity[:,5]))
    for sub,rank in ((K,8),(K.subs(M,0),6)):
        cols = sub.rref()[1]
        rows = sub[:,cols].T.rref()[1]
        det = s.factor(sub[rows,cols].det())
        assert len(cols) == rank and len(s.Poly(det,L,M).terms()) == 1
        assert not det.has(L) and (rank == 8 or not det.has(M))
    G = s.Matrix([[1,I,0,0],[1,-I,0,0],[0,0,1,0],[0,0,0,1]])
    pairs = list(combinations_with_replacement(range(4),2))
    S = s.Matrix([[G[a,c]*G[b,d]+(G[a,d]*G[b,c] if c!=d else 0)
                   for c,d in pairs] for a,b in pairs])
    entries = {'0012':4,'0033':2*I*L-2*M,'0211':-4*I,'0222':1,
               '0313':-2,'1102':-4,'1133':2*I*L+2*M,'1200':4*I,
               '1222':1,'1303':-2,'2202':-I,'2212':-I,
               '3300':-2*L-2*I*M,'3311':-2*L+2*I*M}
    zero(S*K*S.T-s.Matrix([[entries.get(u+v,0) for v in labels] for u in labels]))
    u = s.Symbol('u')
    g = (1,-1,I,u)
    R = (1,-1,-I,u)
    S = (-1,1,I,u)
    A0 = (1,1,-1,1)
    B0 = (-1,-1,1,1)
    for E,O,f,left,right in [(g,g,-I,1,-1),(A0,B0,-1,-1,-1),(R,S,I,-1,1)]:
        image = diag(T,E,O)
        zero([s.rem(s.expand(image[w]-f*v.subs({L:left*L,M:right*M})),u**2+I,u)
              for w,v in T.items()])
    assert all(s.rem(s.sympify(x**2)-s.S.One/d,u**2+I,u)==0
               for x,d in zip(R,D0))
    assert all(s.rem(s.sympify(y+x**5),u**2+I,u)==0 for x,y in zip(R,S))


if __name__ == '__main__':
    pure()
    quadratic()
    cubic()
    opposites()
    print('PASS: the quadratic and cubic charts, shear ranks, opposite swaps and both stabilizer jumps')
