"""Exact extreme tangent weights and the extra torus on the anti-diagonal chart."""
import json
import sympy as sp
from verify_double_middle_closed_gates import double_middle_display
from verify_finite_torus_all_tangents import schur_blocks, ROWS, COLS


def verify():
    a,p,q,r,t,z = sp.symbols('a p q r t z')
    delta = p*t-q*r
    divisor = (a+1)*p*t+a*r*r+q*q
    tensor = double_middle_display('diagonal',a,a,sp.Matrix([[p,q],[r,t]]))
    blocks,pivots = schur_blocks(tensor,(0,1,1,2),(a,p,q,r,t),(a,a-1,delta),ROWS,COLS)
    assert pivots == ['-a/(a - 1)**2']*2
    N = sp.Matrix([[a*p*t+q*q,-t*(a*r+q)],[-p*(a*r+q),a*r*r+p*t]])/(a*delta)
    assert sp.factor(N.det()) == 1/a
    for degree,rows,cols,scale,minor in [
        (1,[4,5,6,7,0,1],[0,1,4,5,2,3],1,a*a*(a-1)**2*delta**2),
        (7,[0,1,2,3,4,5],[2,3,6,7,4,5],a*(a-1),delta**2)]:
        M = blocks[degree]
        assert M.shape == (8,8)
        P = M.extract(rows,cols)
        assert sp.factor(P.det()-minor) == 0
        ir = [j for j in range(8) if j not in rows]
        ic = [j for j in range(8) if j not in cols]
        residual = M.extract(ir,ic)-M.extract(ir,cols)*P.inv()*M.extract(rows,ic)
        assert (residual-scale*divisor*N).applyfunc(sp.factor) == sp.zeros(2)
    anti = double_middle_display('diagonal',a,a,sp.Matrix([[0,z],[1,0]]))
    mu = [(-1,-1,0,0),(0,1,0,1)]*2
    assert all(sum(mu[i][word[i]] for i in range(4)) == 0
               for word,value in anti.items() if value != 0)
    lam = (0,1,1,2)
    expected = (0,3,4,7)
    for i in range(4):
        combined = [3*lam[j]+mu[i][j] for j in range(4)]
        assert tuple(v-min(combined) for v in sorted(combined)) == expected
    # Every removed lambda-positive coefficient remains strictly positive.
    from itertools import product
    for word in product(range(4),repeat=4):
        old = sum(lam[j] for j in word)-4
        if old > 0:
            assert 3*old+sum(mu[i][word[i]] for i in range(4)) > 0
    return {'field':'Q[a,p,q,r,t,1/(a*(a-1)*(p*t-q*r))]',
            'extreme_kernel_off_G':[0,0],'extreme_kernel_on_G':[2,2],
            'G':str(divisor),'extra_torus_weights':mu,
            'refined_four_distinct_weights':expected,'result':'PASS'}


if __name__ == '__main__':
    print(json.dumps(verify(),indent=2))
