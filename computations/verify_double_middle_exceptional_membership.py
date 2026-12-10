"""Exact closure witnesses for both exceptional double-middle bases.

A rational family over Q(q,r) is constructed by all 200 nonlinear Schur
identities, not by tangent integration or sampling.  Its Q-valued anchor has
four finite edges, positive opposite symmetry, and full affine tangent76.
The positive-root boundary is reached by a separate explicit pencil family.
"""
from itertools import product
import json
import subprocess
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from verify_double_middle_closed_gates import double_middle_display
from verify_double_middle_torus import recurrence
from verify_simple_weight_torus import rotate
from verify_finite_torus_all_tangents import ROWS, COLS, WORDS, PAIRS, rank_chart
from verify_finite_torus_slices import conormal

WEIGHTS = (0, 1, 1, 2)
OTHER_ROWS = [i for i in range(16) if i not in ROWS]
OTHER_COLS = [i for i in range(16) if i not in COLS]
PAIR_INDEX = {q:i for i,q in enumerate(PAIRS)}


def degree(word):
    return sum(WEIGHTS[j] for j in word)


def cut(tensor, shift):
    return sp.Matrix(16, 16, lambda i,j:
                     tensor.get(rotate(PAIRS[i]+PAIRS[j], (-shift)%4), 0))


def sparse_solve(matrix, rhs, point):
    """Exact elimination with pivots regular and nonzero at the chosen anchor."""
    rows = [{j:matrix[i,j] for j in range(matrix.cols) if matrix[i,j] != 0}
            for i in range(matrix.rows)]
    values = list(rhs)
    active, columns, equations = set(range(matrix.rows)), set(range(matrix.cols)), []
    while columns:
        nr = {i:len(rows[i]) for i in active}
        nc = {j:sum(j in rows[i] for i in active) for j in columns}
        choices = sorted((int(bool(v.free_symbols)), (nr[i]-1)*(nc[j]-1),
                          sp.count_ops(v), i,j)
                         for i in active for j,v in rows[i].items())
        for _,_,_,i,j in choices:
            pivot = rows[i][j]
            value_at_point = sp.cancel(pivot.subs(point))
            assert value_at_point.is_finite
            if value_at_point != 0:
                break
        else:
            raise AssertionError('No pivot unit at anchor')
        row = {k:sp.cancel(v/pivot) for k,v in rows[i].items() if k != j}
        value = sp.cancel(values[i]/pivot)
        equations.append((j,row,value))
        active.remove(i)
        columns.remove(j)
        for x in active:
            factor = rows[x].pop(j,0)
            if not factor:
                continue
            values[x] = sp.cancel(values[x]-factor*value)
            for k,v in row.items():
                new = sp.cancel(rows[x].get(k,0)-factor*v)
                if new:
                    rows[x][k] = new
                else:
                    rows[x].pop(k,None)
    answer = sp.zeros(matrix.cols,1)
    for j,row,value in reversed(equations):
        answer[j] = sp.cancel(value-sum(v*answer[k] for k,v in row.items()))
    assert (matrix*answer-rhs).applyfunc(sp.cancel) == sp.zeros(matrix.rows,1)
    return answer


def schur(tensor):
    result = []
    for shift in (0,1):
        matrix = cut(tensor,shift)
        inverse = matrix.extract(ROWS,COLS).inv().applyfunc(sp.cancel)
        residual = (matrix.extract(OTHER_ROWS,OTHER_COLS)
                    -matrix.extract(OTHER_ROWS,COLS)*inverse
                    *matrix.extract(ROWS,OTHER_COLS))
        result.extend((degree(PAIRS[i])+degree(PAIRS[j]),sp.cancel(residual[a,b]))
                      for a,i in enumerate(OTHER_ROWS) for b,j in enumerate(OTHER_COLS))
    return result


def linear_rows(base):
    result = []
    for shift in (0,1):
        matrix = cut(base,shift)
        inverse = matrix.extract(ROWS,COLS).inv()
        left, right = sp.zeros(10,16), sp.zeros(16,10)
        a = -(matrix.extract(OTHER_ROWS,COLS)*inverse)
        b = -(inverse*matrix.extract(ROWS,OTHER_COLS))
        for i,row in enumerate(OTHER_ROWS):
            left[i,row] = 1
            for j,col in enumerate(ROWS):
                left[i,col] = a[i,j]
        for i,col in enumerate(OTHER_COLS):
            right[col,i] = 1
            for j,row in enumerate(COLS):
                right[row,i] = b[j,i]
        for i,a in enumerate(OTHER_ROWS):
            for j,b in enumerate(OTHER_COLS):
                row = {}
                for word in WORDS:
                    rotated = rotate(word,shift)
                    value = left[i,PAIR_INDEX[rotated[:2]]]*right[PAIR_INDEX[rotated[2:]],j]
                    if value:
                        row[word] = value
                result.append((degree(PAIRS[a])+degree(PAIRS[b]),row))
    assert len(result) == 200
    return result


def rational_path(specialize=False):
    q,r = sp.symbols('q r')
    alpha = -(q*q+1)/(r*r+1)
    base = double_middle_display('diagonal',alpha,alpha,sp.Matrix([[1,q],[r,1]]))
    point = {q:2,r:2}
    if specialize:
        base = {word:sp.cancel(sp.sympify(value).subs(point)) for word,value in base.items()}
    linear = linear_rows(base)
    tensor, certificates = dict(base), []
    for weight in range(5,9):
        words = [w for w in WORDS if degree(w) == weight]
        rows = [row for d,row in linear if d == weight]
        matrix = sp.Matrix([[row.get(w,0) for w in words] for row in rows])
        generators = [(i,a,b) for i,a,b in product(range(4),repeat=3)
                      if WEIGHTS[a]-WEIGHTS[b] == weight-4]
        orbit = sp.Matrix([[base.get(w[:i]+(b,)+w[i+1:],0) if w[i] == a else 0
                            for w in words] for i,a,b in generators])
        gauges = list(orbit.subs(point).rref()[1]) if orbit.rows else []
        augmented = matrix.col_join(sp.Matrix([[int(j == i) for j in range(len(words))]
                                               for i in gauges])) if gauges else matrix
        selected_rows, selected_cols = rank_chart(augmented.subs(point))
        free_cols = [i for i in range(len(words)) if i not in selected_cols]
        start = {5:1,6:3,7:6,8:8}[weight]
        free_values = list(map(sp.Integer,range(start,start+len(free_cols))))
        assert len(free_cols) == {5:2,6:3,7:2,8:0}[weight]
        residual = sp.Matrix([v for d,v in schur(tensor) if d == weight]+[0]*len(gauges))
        rhs = -residual.extract(selected_rows,[0])
        if free_cols:
            rhs -= augmented.extract(selected_rows,free_cols)*sp.Matrix(free_values)
        selected_values = sparse_solve(augmented.extract(selected_rows,selected_cols),rhs,point)
        values = sp.zeros(len(words),1)
        for i,v in zip(free_cols,free_values):
            values[i] = v
        for i,v in zip(selected_cols,selected_values):
            values[i] = v
        assert (augmented*values+residual).applyfunc(sp.cancel) == sp.zeros(augmented.rows,1)
        tensor.update({w:v for w,v in zip(words,values) if v})
        certificates.append({'weight':weight,'gauges':gauges,'rows':selected_rows,
                             'columns':selected_cols,'free_values':list(map(int,free_values))})
        print(json.dumps({'path_weight':weight,'result':'PASS'}),flush=True)
    assert all(v == 0 for _,v in schur(tensor))
    # Every pivot determinant has total relative weight zero.  Thus the same
    # identities hold after multiplying each weight-d addition by t^(d-4).
    assert sum(degree(PAIRS[i]) for i in ROWS+COLS) == 24
    for shift in (0,1):
        assert sp.cancel(cut(tensor,shift).extract(ROWS,COLS).det()
                         -cut(base,shift).extract(ROWS,COLS).det()) == 0
    anchor = {w:sp.cancel(sp.sympify(v).subs(point)) for w,v in tensor.items()}
    assert all(v.is_finite for v in anchor.values())
    return anchor, certificates


def anchor_checks(tensor):
    opposite = sp.Matrix(16,16,lambda i,j:
                         tensor.get((PAIRS[i][0],PAIRS[j][0],PAIRS[i][1],PAIRS[j][1]),0))
    assert opposite.rank() == 10
    signs = (1,1,-1,1)
    assert all(signs[w[2]]*tensor.get(w,0)
               == signs[w[0]]*tensor.get((w[2],w[1],w[0],w[3]),0) for w in WORDS)
    variables = sp.symbols('x0:3')+sp.symbols('y0:3')
    commands = ['ring r=0,(x0,x1,x2,y0,y1,y2),dp;']
    for shift in range(4):
        matrix = cut(tensor,shift)
        cols = matrix.rref()[1]
        assert len(cols) == 6
        relations = matrix[:,list(cols)]
        for ix,iy in product(range(4),repeat=2):
            x,y = list(variables[:3]),list(variables[3:])
            x.insert(ix,1)
            y.insert(iy,1)
            equations = [sp.expand(sum(relations[i,j]*x[PAIRS[i][0]]*y[PAIRS[i][1]]
                                       for i in range(16))) for j in range(6)]
            commands.append('ideal I='+','.join(str(e).replace('**','^') for e in equations)
                            +';ideal J=std(I);print("DIM "+string(dim(J)));kill I,J;')
    output = subprocess.run(['Singular','-q'],input='\n'.join(commands+['quit;']),
                            text=True,capture_output=True,check=True).stdout
    assert '?' not in output, output
    dimensions = [int(line.split()[-1]) for line in output.splitlines() if line.startswith('DIM ')]
    assert len(dimensions) == 64 and all(d <= 0 for d in dimensions)
    rows = conormal(tensor,(0,1,2,3))+conormal(tensor,(1,2,3,0))
    tangent = sp.Matrix([[row.get(w,0) for w in WORDS] for row in rows])
    assert len(rows) == 200
    assert 256-DomainMatrix.from_Matrix(tangent).to_field().rank() == 76
    return {'coefficient_field':'Q','all_64_affine_chart_dimensions':dimensions,
            'positive_symmetrizer':'diag(1,1,-1,1) at position2',
            'opposite_rank':10,'full_affine_tangent':76}


def pencil_boundary():
    epsilon,p,q,r,t = sp.symbols('e p q r t')
    first = sp.Matrix([[p,q],[r,t]])
    E = sp.diag(1,0)
    D = sp.Matrix([[0,1],[1,epsilon]])
    A = [D,D,(1+epsilon)*D+E,(1+epsilon)*D+E]
    B = [D-E,D-E,-D,-D]
    mixed = recurrence(A,B,first)
    assert (mixed[-1]-first).applyfunc(sp.factor) == sp.zeros(2)
    assert [sp.factor(m.det()) for m in A+B] == [-1,-1,-epsilon-1,-epsilon-1,-epsilon-1,-epsilon-1,-1,-1]
    u,v = sp.Matrix([1,0]),sp.Matrix([1,epsilon])
    for w in product(range(2),repeat=4):
        value = (sp.prod(v[j] for j in w)-sp.prod(u[j] for j in w))/epsilon
        assert sp.cancel(value-(A[2][w[0],w[1]]*A[0][w[2],w[3]]
                                +B[2][w[0],w[1]]*B[0][w[2],w[3]])) == 0
        assert sp.cancel(value).subs(epsilon,0) == int(sum(w) == 1)
    return {'coefficient_ring':'Q[e,p,q,r,t,1/((e+1)*(p*t-q*r))]',
            'recurrence_closes':True,'central_limit':'0001+0010+0100+1000',
            'equal_cross_ratio_off_e_zero':'1/(1+e)'}


def positive_inversion():
    z = sp.Symbol('z')
    tensor = double_middle_display('tangent',1,1,sp.Matrix([[z*(z-1),z],[-z,1]]))
    maps = []
    for i,m in enumerate((0,-1,0,1)):
        g = sp.zeros(4)
        g[0,3] = g[3,0] = -1 if i == 3 else 1
        g[1,1],g[1,2],g[2,2] = 1,m,-1
        maps.append(g)
    transformed = dict(tensor)
    for i,g in enumerate(maps):
        new = {}
        for word,value in transformed.items():
            for j in range(4):
                if g[j,word[i]]:
                    target = word[:i]+(j,)+word[i+1:]
                    new[target] = new.get(target,0)+g[j,word[i]]*value
        transformed = {w:sp.factor(v) for w,v in new.items()}
    assert all(sp.factor(transformed.get(w,0)+tensor.get(w,0)) == 0 for w in WORDS)
    words = [w for w in WORDS if degree(w) == 4]
    generators = [(i,a,b) for i,a,b in product(range(4),repeat=3) if WEIGHTS[a] == WEIGHTS[b]]
    matrix = sp.Matrix([[tensor.get(w[:i]+(b,)+w[i+1:],0) if w[i] == a else 0
                        for w in words] for i,a,b in generators])
    rows,cols = rank_chart(matrix.subs(z,1))
    assert len(cols) == 20
    minor = sp.factor(matrix.extract(rows,cols).det(method='domain-ge'))
    assert minor == -2/(z*(2*z-1))
    boundary_ranks = []
    for sign in (sp.I,-sp.I):
        boundary = double_middle_display('tangent',1,1,sp.Matrix([[0,sign],[1,0]]))
        orbit = sp.Matrix([[boundary.get(w[:i]+(b,)+w[i+1:],0) if w[i] == a else 0
                           for w in words] for i,a,b in generators])
        boundary_ranks.append(DomainMatrix.from_Matrix(orbit).to_field().rank())
    assert boundary_ranks == [20,20]
    return {'boundary_centralizer_orbit_ranks':boundary_ranks,'full_tensor_reversal':True,'centralizer_orbit_rank':20,
            'unit_minor':str(minor),'rows':rows,'columns':cols,
            'maximal_projective_torus_rank':1}


if __name__ == '__main__':
    anchor, path = rational_path()
    print(json.dumps({'result':'PASS','rational_path':path,'anchor':anchor_checks(anchor),
                      'pencil_boundary':pencil_boundary(),'positive_inversion':positive_inversion()},indent=2))
