"""Restriction of SL(4)^4 invariants to the 192-fold pure-square cover.

The proof in sklyanin_four_compact.tex shows that weights <6 are determined
on the repeated-root locus; weight 6 needs one more point off that locus.
No generic-rank or floating point assumptions are used.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, product
import sympy as s
from verify_central_pbw_support_zero_pure_square_family import word_classes

classes = word_classes()
U,V,W = s.symbols("U V W")
A = 2*U**2-5*V
B = V**2
C = U*W
D = -3*V**3+15*V*C-48*W**2
E = V*C-6*W**2


def triple(weights):
    h,d,e,r,p,q = map(s.sympify,weights)
    assert all(s.expand(t)==0 for t in (h*h-d*r,e*(p+q)-2*d*r,p*q+e*e-r*r-d*d))
    x,y,z = -(p-q)**2/4,(r-d)**2,(r+d)**2
    return {U:x+y+z,V:x*y+y*z+x*z,W:x*y*z}


def sign(word):
    return (-1)**sum(i>j for i,j in combinations(word,2))


def adj(T):
    # 1/3! times the contraction of three copies with the four epsilons.
    out = defaultdict(int)
    for a,b,c in combinations(T,3):
        columns = list(zip(a,b,c))
        if any(len(set(x))!=3 for x in columns):
            continue
        word = tuple(6-sum(x) for x in columns)
        val = T[a]*T[b]*T[c]
        for x,u in zip(columns,word):
            val *= sign(x+(u,))
        out[word] += val
    return out


def mat(T,i):
    M = s.zeros(16)
    j,k = [z for z in [1,2,3] if z!=i]
    for w,v in T.items():
        M[4*w[0]+w[i],4*w[j]+w[k]] = v
    return M


def test(weights):
    t = triple(weights)
    T = {w:s.sympify(weights[z]) for w,z in classes.items() if weights[z]!=0}
    dual = adj(T)
    for i in (1,2):
        M = mat(T,i)*mat(dual,i).T
        expected = [32*A,256*(A**2-3*B+8*C),
                    2048*(A**3-3*A*B+6*A*C+2*D +
                          (0 if i==1 else 6*A*C-18*E))]
        for n,f in enumerate(expected,1):
            assert s.expand((M**n).trace()-f.subs(t)) == 0


def eight():
    # Masks name the first alternating block in each of the four positions.
    masks = (15,15,51,51)
    words = [(w,z) for w,z in classes.items() if z>=3]

    @lru_cache(None)
    def rec(i,flags):
        if i==8:
            return {0:1}
        ids = [2*j+((m>>i)&1) for j,m in enumerate(masks)]
        coeff = defaultdict(int)
        for word,z in words:
            if any(flags[j]>>x&1 for j,x in zip(ids,word)):
                continue
            updated = list(flags)
            sig = 1
            for j,x in zip(ids,word):
                sig *= (-1)**((flags[j]>>(x+1)).bit_count())
                updated[j] |= 1<<x
            for power,n in rec(i+1,tuple(updated)).items():
                coeff[power+{3:0,4:1,5:-1}[z]] += sig*n
        return coeff

    p = s.Symbol("p")
    t = triple((0,0,0,1,p,1/p))
    actual = sum(n*p**j for j,n in rec(0,(0,)*8).items())
    assert s.expand(actual-(6144*A**2-9216*B+32768*C).subs(t))==0
    assert s.Matrix([[-3,8],[-9216,32768]]).det()!=0


def missing_term():
    pivot = [w for w in classes if classes[w]==4]
    labels = list(zip(*pivot))
    words = [tuple(col.index(c) for col,c in zip(labels,w))
             for w,z in classes.items() if z==3]
    assert len(words)==16 and all(len(set(w))==3 for w in words)
    assert all(len(set(w))>1 for w,z in classes.items() if z==5)
    assert all(len({col.index(c) for col,c in zip(labels,w)})>1
               for w,z in classes.items() if z==5)


if __name__=="__main__":
    p = s.Symbol("p")
    test((0,0,0,1,p,1/p))
    test((1,1,s.Rational(1,2),1,s.Rational(7,2),s.Rational(1,2)))
    # Generator 4 divided by four, applied at the p-axis.
    test([s.Rational(c,4) for c in (1,-1,1,-1,1,1)])
    test((0,0,0,0,1,0))
    test((0,0,0,0,0,1))
    disc = U**2*V**2-4*V**3-4*U**3*W+18*U*V*W-27*W**2
    t1,t2 = 32*A,256*(A**2-3*B+8*C)
    t3 = 2048*(A**3-3*A*B+6*A*C+2*D)
    v3 = t3+2048*(6*A*C-18*E)
    assert s.expand(3*t1**3-30*t1*t2+80*t3-8*v3-589824*disc)==0
    eight()
    missing_term()
    print("PASS: weights 2,4,6; eight alternating blocks; missing tangent at rank four")
