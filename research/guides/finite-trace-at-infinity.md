# 非中心な第四切断と跡の極限

[主原稿](../../sections/finite_trace_at_infinity.tex)。[三元のホモトピー](finite-mixed-octic.md)を使い、第四元による右加群商と左加群商の間の逆対合を[最高Ext](../../sections/cyclic_middle_trace.tex)の引戻しで作る。正長の語の作用が可逆となるには、頂点単純の不在が必要である。

- 一般点での跡環を使う。閉繊維ではその環を特殊な経路代数の中心に埋め込んでいない。格子を取る段では全ての語の跡が整である。四次跡と八次跡の同時消滅を排除する段のみ[八次の格子](../../sections/octic_trace_purity.tex)から行列論証を使う。
- 欠損が二頂点にある場合の最後のステップは、二段積の双対像が一つの点に隣接する直線を生むことによる。関係に可分解元がないことは[有限辺の定理](../../sections/ternary_point_subalgebras.tex)から従う。
- 一頂点欠損では次元を 4,3,4,4 の順に置き、最初の二段積の包と残り二段積の包を跡で直交させる。隣接二欠損の証明では両方の三次元頂点を使うので、そのままは移せない。

以下は Python 3 の整数演算で次元候補と上界を確認する。最後の二行二列の例は非斉次な行列環の元の代わりに、斉次な中心多項式の値を使う例である。一般サイズでの存在はFormanekの定理による。

```python
from itertools import product
def cyclic(a): return min(a[j:]+a[:j] for j in range(4))
mixed={cyclic(a) for a in product(range(2,5),repeat=4)
       if min(a)<4==max(a)}
near={a for a in mixed if all(a[j]!=2 or max(a[j-1],a[(j+1)%4])<=3
                              for j in range(4))}
left={a for a in near if all(max(a[j],a[j+2])==4 for j in range(2))}
print(len(mixed),len(near),sorted(left))
assert left=={(3,3,4,4),(3,4,4,4)}
for a,c in product(range(2,5),repeat=2):
    if 2*(a+c-1)<=a*c:
        assert min(a,c)>=3 and max(a,c)==4
        if 2*(a+c)<=a*c: assert a==c==4
# For the adjacent defect, dimensions after projection and dualizing.
assert 3*4-6<7 and 4*3-7==5 and 4*3-8==4
assert 4*3-4==2*(2+3-1) and 4>(4-1)*(2-1)
# A central polynomial in size two, evaluated on two matrix units.
def mul(a,b):
    return tuple(tuple(sum(x*y for x,y in zip(r,c)) for c in zip(*b)) for r in a)
a=((0,1),(0,0)); b=((0,0),(1,0))
c=tuple(tuple(x-y for x,y in zip(r,s)) for r,s in zip(mul(a,b),mul(b,a)))
assert mul(c,c)==((1,0),(0,1))
print('dimension bounds and commutator square checked')
```

```text
17 5 [(3, 3, 4, 4), (3, 4, 4, 4)]
dimension bounds and commutator square checked
```
