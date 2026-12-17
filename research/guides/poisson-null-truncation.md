# 可換零ファイバーの五次打切り

[主原稿](../../sections/poisson_null_truncation.tex)。[三室での九次上界](../../sections/polynomial_null_poisson.tex)と[中心成分](../../sections/polynomial_six_recovery.tex)から出発する。被約な零ファイバーで点ごとの消滅を用いる。七次以上の各指標に対して可積分式だけでの余次元を求め、表の単項式の倍に単位行を足した場合の余次元が零であることを検査する。全ての行列は整数行列で階数は有理数上のもの。列は正重みから作るため各室の最大重みまでで尽きる。

ルートから PYTHONPATH=computations を付けて Python 3.11 以上と SymPy で実行する。[各室と係数](../../computations/verify_poisson_null_degree.py)および[接空間の入力](../../computations/verify_polynomial_poisson_dimensions.py)を使う。最初の三行は室ごとに七次からの列数と単項式追加前の余次元を並べる。次の三行は初期形の接空間次元。最後は室番号と新しい重みに対する非正および重み一の添字。

```python
from verify_poisson_null_degree import *
from verify_polynomial_poisson_dimensions import gradient,monomials,rational_form
from sympy import Matrix,Poly,diff,zeros
def high(lam,C):
    w,v,f=positive_form(lam)
    by_pair=relations(v,f)
    ht=lambda h:sum(a*b for a,b in zip(h,lam,strict=True))
    bound=max(map(ht,w))
    layer={ZERO:[()]}
    result=[]
    for n in range(1,bound+1):
        nxt={}
        for x,terms in layer.items():
            for i,a in enumerate(w):
                y=tuple(map(sum,zip(x,a,strict=True)))
                if ht(y)<=bound:
                    for t in terms:
                        if not t or t[-1]<=i:nxt.setdefault(y,[]).append(t+(i,))
        layer=nxt
        if n<7: continue
        count=dim=0
        for y in set(w)&layer.keys():
            terms=layer[y]
            count+=len(terms)
            dim+=len(terms)-block_rank(terms,by_pair)
            ids={t:i for i,t in enumerate(terms)}
            rows={}
            for t in terms:
                if any(set(S)<=set(t) for S in C):
                    rows[len(rows)]={ids[t]:1}
                for pair in set(combinations(t,2)):
                    for r in by_pair.get(pair,()):
                        u=list(t)
                        for j in pair:u.remove(j)
                        rows[len(rows)]={ids[tuple(sorted(u+list(b)))]:z for b,z in r.items()}
            assert DomainMatrix(rows,(len(rows),len(ids)),sp.ZZ).rank()==len(ids)
        result.append((count,dim))
    print(lam,result)
for L,C in zip(CHAMBERS,[[(0,5,10)],[(4,8),(0,4,10)],[]],strict=True):
    high(L,C)
x,y,z,w=X
def d2(a):
    return [diff(a[j],X[i])-diff(a[i],X[j]) for i,j in combinations(range(4),2)]
basis=[d2(m*(X[i]*gradient(X[j])-X[j]*gradient(X[i])))
       for i,j in combinations(range(4),2) for m in monomials(X,2)]
def wedge(a,b):
    return sum((-1)**(i in (1,4))*a[i]*b[5-i] for i in range(6))
for k in (x*z*z+y**3,x*z*z+y**3+w*x*x,x*z*z+y*y*z+w*x*x):
    a=d2(rational_form(w,k,1,3))
    P=[Poly(wedge(a,b),*X) for b in basis]
    R=Matrix([[p.coeff_monomial(m) for m in monomials(X,4)] for p in P])
    assert R.to_DM().rank()==23
    print(k,45-23)
for i,lam in enumerate(CHAMBERS[:2]):
    weights,t,_=positive_form(lam)
    a,b,c,d,e,f=t[:6]
    r,s,u,v=t[8],t[9],t[10],t[12]
    rel={sp.expand(sum(z*prod(t[k] for k in h) for h,z in row.items()))
         for rows in relations(t,positive_form(lam)[2]).values() for row in rows}
    tests=[a*(u+3*s)]
    if i==0:
        tests.extend([d*(3*u+s),4*a*v+(2*b-c)*d,2*u*e+u*f-f*s+4*t[11]*d-(2*b+3*c)*v])
    else:
        tests.extend([4*a*v,r*(3*d+2*e),v*(d+2*e),2*u*d+u*e-e*s-(2*b+3*c)*v])
    assert all(sp.expand(h) in rel or -sp.expand(h) in rel for h in tests)
    for L in [(0,1,2,4)]+[(0,2,3,6)]*i:
        H=[sum(a*b for a,b in zip(k,L)) for k in weights]
        print(i+1,L,[j for j,y in enumerate(H) if y<=0],[j for j,y in enumerate(H) if y==1])
```

```text
(0, 1, 4, 6) [(161, 1), (85, 0), (43, 0), (15, 0), (6, 0)]
(0, 3, 5, 9) [(201, 10), (135, 4), (86, 2), (49, 1), (26, 0), (12, 0), (6, 0), (2, 0), (1, 0)]
(0, 6, 8, 9) [(141, 0), (67, 0), (24, 0), (7, 0), (0, 0), (0, 0)]
x0*x2**2 + x1**3 22
x0**2*x3 + x0*x2**2 + x1**3 22
x0**2*x3 + x0*x2**2 + x1**2*x2 22
1 (0, 1, 2, 4) [3, 12] [0, 4, 5, 9, 10]
2 (0, 1, 2, 4) [8, 12] [0, 3, 4, 9, 10]
2 (0, 2, 3, 6) [12] [0, 3, 4, 8]
```
