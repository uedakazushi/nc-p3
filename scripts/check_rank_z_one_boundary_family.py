#!/usr/bin/env python3
"""2026-12-02 / v1. Polynomial rank-Z-one family with two finite and two infinite edges.

At tau=1: four scalar centralizers, four one-dimensional completion kernels,
and relation edges R1,R2 finite. R3,R0 contain explicit lines at all parameters.
The universal block quotient below certifies non-AS for the entire family.
"""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'computations'))
import sympy as sp
from check_finite_edge_completion_moment import INDEX,commutator,companion_operator,finite_edge_charts,unit
from check_finite_edge_completion_search import fixed_input
from check_fixed_edge_reconstruction import reconstruct
from check_marked_completion_frobenius import traceless_centralizer_dimension,rotate_completion,normal_form_tensor
from frobenius_tensor import flatten,rotate,reconstructed_windows
from tensor_symmetrization import symmetrizer_space
from verify_quartic_obstruction import relation_matrix,quintic_d3_rank
from general_cut_tor import quintic_d2_matrix


def family(tau):
    tau=sp.sympify(tau)
    F=fixed_input();X=F[0]+F[1]+tau*F[2]
    phi=sp.Matrix([[1,0,0]]);zeta=sp.Matrix([1,-1,0])
    Y=X+zeta*phi-sp.eye(3)/3
    Q=(X,Y,unit(0,2)+tau*unit(1,0)+tau*unit(2,0))
    P=(sp.Matrix([[-sp.Rational(1,3),0,sp.Rational(1,2)],
                  [tau/2,-sp.Rational(1,3),1],
                  [tau/2,0,sp.Rational(2,3)]]),
       Y/2,X/2+unit(0,0)-sp.eye(3)/3)
    G=(sp.Matrix([[sp.Rational(1,2),sp.Rational(1,2),0],
                  [0,0,-sp.Rational(1,2)],[0,0,-sp.Rational(1,2)]]),
       sp.Matrix([[-sp.Rational(1,6),sp.Rational(1,2),0],
                  [-tau/2,sp.Rational(1,3),sp.Rational(1,2)],
                  [-tau/2,-tau/2,-sp.Rational(1,6)]]),
       -tau*(sp.ones(3)-sp.eye(3))/2)
    return G,F,Q,P


def zero(M):return M.applyfunc(sp.expand)==sp.zeros(*M.shape)


def check_completion_and_edges():
    tau=sp.symbols('tau');G,F,Q,P=family(tau)
    assert all(sp.trace(H)==0 for T in(G,F,Q,P)for H in T)
    assert all(sp.expand(commutator(G[a],F[c])[b,d]+commutator(Q[b],P[d])[a,c])==0 for a,b,c,d in INDEX)
    assert G==tuple(H.applyfunc(sp.expand)for H in reconstruct([[commutator(q,p)for p in P]for q in Q[:2]]))
    assert sp.factor((Q[1]+sp.eye(3)/3).det())==1+tau
    print('PASS all 81 completion equations over QQ[tau], trace zero, reconstruction and det(A_phi)=1+tau.')
    # The two projective lines are explicit scheme inclusions, checked by
    # substitution, not inferred from a Groebner failure or reduced points.
    u,w=sp.symbols('u w');line=sp.Matrix([u,w,-u-w]);v=sp.eye(3)[:,2]
    assert zero(line.T*G[2].T-tau*line.T/2)
    Pl=sum((line[i]*P[i]for i in range(3)),sp.zeros(3))
    assert zero((Pl.T*v)[:2,:])
    Qline=sum((line[i]*Q[i]for i in range(3)),sp.zeros(3))
    assert zero((v.T*Qline)[:,:2])
    assert zero(G[2].T*line-tau*line/2)
    G0,F0,Q0,P0=family(sp.Integer(0));xi=sp.Matrix([u,w,0])
    Fxi=sum((xi[i]*F0[i]for i in range(3)),sp.zeros(3))
    assert zero(v.T*Fxi-u*v.T) and Q0[2]*xi==sp.zeros(3,1)
    print('PASS projective lines on adjacent edges R3 and R0 for every tau, and the extra line on R1 at tau=0.')
    point=family(sp.Integer(1));G,F,Q,P=point
    assert [traceless_centralizer_dimension(T)for T in(G,F,Q,P)]==[0]*4
    rot=point
    for cut in range(4):
        assert 48-companion_operator(rot[1],rot[2]).rank()==1
        rot=rotate_completion(*rot)
    print('PASS tau=1: all four scalar centralizers and all four completion kernels dimension one.')
    rot=point
    for cut in range(2):
        bounds=finite_edge_charts(rot[1],rot[2])
        assert len(bounds)==9
        print('PASS tau=1 actual relation edge',cut+1,': pure leading powers in all nine charts',bounds,flush=True)
        rot=rotate_completion(*rot)
    print('The finite-edge checks do not assert reducedness or exact lengths. Uniform non-AS is certified separately below.')


def mixed_window(F,Q):
    columns=[]
    for d in range(3):
        r=sp.zeros(4)
        r[d+1,0]=1
        for b in range(3):
            for c in range(3):r[b+1,c+1]=F[c][b,d]
        columns.append(r.reshape(16,1))
    for a in range(3):
        r=sp.zeros(4)
        r[0,a+1]=1
        for b in range(3):
            for c in range(3):r[b+1,c+1]=Q[b][a,c]
        columns.append(r.reshape(16,1))
    return sp.Matrix.hstack(*columns)


def check_uniform_growth():
    tau=sp.symbols('tau')
    completion=family(tau)
    windows=[None]*4
    for shift in range(4):
        _,F,Q,_=completion
        windows[(shift+1)%4]=mixed_window(F,Q)
        completion=rotate_completion(*completion)
    check=reconstructed_windows(normal_form_tensor(*family(1)))
    for i in range(4):
        assert windows[i].subs(tau,1).row_join(relation_matrix(check[i])).rank()==6
    ell=sp.Matrix([[-tau/2,0,0,1]])
    X=sp.Matrix([[-1,1,0,-1],[-sp.Rational(2,3),0,1,-1]])
    Z=sp.Matrix([[-sp.Rational(1,2),1,0,-1],[-sp.Rational(1,6),0,1,-1]])
    assert (X*sp.kronecker_product(ell,sp.eye(4))*windows[0]).applyfunc(sp.expand)==sp.zeros(2,6)
    assert (Z*sp.kronecker_product(sp.eye(4),ell)*windows[3]).applyfunc(sp.expand)==sp.zeros(2,6)
    first=sp.kronecker_product(X,sp.eye(4))*windows[1]
    second=sp.kronecker_product(sp.eye(4),Z)*windows[2]
    insertions=sp.kronecker_product(first,sp.eye(2)).row_join(sp.kronecker_product(sp.eye(2),second))
    left=sp.Matrix([
        [1,-1,0,1,0,-1,1,-2,0,1,0,-1,1,0,0,0],
        [1,0,0,0,1,-1,1,0,-1,1,0,0,0,1,0,0],
        [0,0,0,-1,0,0,-1,1,0,0,0,1,0,0,1,0],
        [0,0,0,0,0,0,0,-1,0,0,0,0,0,0,0,1]])
    assert (left*insertions).applyfunc(sp.expand)==sp.zeros(4,24)
    assert left[:,12:16]==sp.eye(4)
    assert insertions.subs(tau,1).rank()==12
    print('Q[tau]-PASS: outer relations vanish under constant 2-dimensional quotients.',flush=True)
    print('Q[tau]-PASS: inner 16x24 insertion has a constant rank4 left quotient; rank12 at tau=1.',flush=True)
    print('All tau: block quotient dimension >=4, hence path growth >=4^m and non-AS.',flush=True)


def check_tau_one_invariants():
    G,F,Q,P = family(1)
    tensor = normal_form_tensor(G,F,Q,P)
    assert [flatten(tensor,(i,)) for i in range(4)] == [4]*4
    assert [flatten(tensor,(i,(i+1)%4)) for i in range(4)] == [6]*4
    assert flatten(tensor,(0,2)) == 15
    print('PASS singleton ranks4, adjacent ranks6, opposite rank15.',flush=True)
    windows = reconstructed_windows(tensor)
    jacobians = []
    for window in windows:
        assert all(r.get((0,0),0) == 0 for r in window)
        jacobian = sp.Matrix([[r.get((a+1,0),0) for a in range(3)]
                              +[r.get((0,b+1),0) for b in range(3)] for r in window])
        jacobians.append(jacobian.rank())
    assert jacobians == [6]*4
    print('Marked point Jacobian ranks=',jacobians,flush=True)
    for name,triple in zip(('G','F','Q','P'),(G,F,Q,P)):
        words = [()]
        matrices = [sp.eye(3)]
        frontier = [((),sp.eye(3))]
        for length in range(1,5):
            frontier = [(word+(j,),m*triple[j]) for word,m in frontier for j in range(3)]
            words.extend(word for word,_ in frontier)
            matrices.extend(m for _,m in frontier)
            table = sp.Matrix.hstack(*(m.reshape(9,1) for m in matrices))
            pivots = sp.polys.matrices.DomainMatrix.from_Matrix(table).to_field().rref()[1]
            if len(pivots) == 9:
                chosen = list(pivots)
                determinant = table[:,chosen].det(method='domain-ge')
                assert determinant
                print('Generated algebra',name,'dimension9','max word length',length,
                      'basis words',[words[j] for j in chosen],
                      'determinant',determinant,flush=True)
                break
        else:
            raise AssertionError((name,'did not generate Mat3'))
    for a,b in ((0,1),(0,2),(0,3),(1,2),(1,3),(2,3)):
        rotated = rotate(tensor,a)
        for sign in (1,-1):
            space = symmetrizer_space(rotated,b-a,sign)
            assert len(space)==0, (a,b,sign)
    print('PASS all twelve signed pair symmetrizer spaces are zero.',flush=True)

def check_tau_one_quintic():
    windows=reconstructed_windows(normal_form_tensor(*family(1)))
    for start in range(4):
        d2=quintic_d2_matrix(windows,start)
        assert d2.shape==(140,120)
        rank=len(sp.polys.matrices.DomainMatrix.from_Matrix(d2).to_field().rref()[1])
        assert rank==84 and quintic_d3_rank(windows,start)==36
    print('PASS all four cuts: A4=35, d2 rank84, A5=56, d3 rank36; exact through degree5.',flush=True)


def main():
    check_completion_and_edges()
    check_uniform_growth()
    check_tau_one_invariants()
    check_tau_one_quintic()


if __name__=='__main__':
    main()
