#!/usr/bin/env python3
"""Small exact Ore relative-Jacobian blocks, reusing the canonical Schur helper.

Run from the repository root, with no stored JSON input:
    python computations/verify_central_pbw_support_one_ore_weights.py
    python computations/verify_central_pbw_support_one_ore_weights.py --output /tmp/ore-weights.json

Only first derivatives in weights +/-1,+/-2,+/-3 are computed.
The default output is deterministic JSON; --verbose writes progress to stderr.
No full nineteen-variable higher obstruction is constructed or rerun.
"""
import argparse
import json
from pathlib import Path
import sys
import time
import sympy as sp
from sympy.polys.matrices import DomainMatrix

ROOT=Path(__file__).resolve().parent
if not (ROOT/'verify_central_pbw_support_one_ore_nilpotent.py').is_file():
    ROOT=Path.cwd()/'computations'
sys.path.insert(0,str(ROOT))
import verify_central_pbw_support_one_ore_nilpotent as known

base=known.base
WEIGHT=(0,1,-1,0)
A,B,S,H=sp.symbols('a b s h')
POINT={A:-1,B:1,S:0,H:0}
VERBOSE=False

def progress(*values):
    if VERBOSE:print(*values,file=sys.stderr,flush=True)

def orbit(tensor,words,weight):
    units=[(i,j) for i in range(4) for j in range(4)
           if WEIGHT[i]-WEIGHT[j]==weight]
    index={word:i for i,word in enumerate(words)}
    out=sp.zeros(len(words),4*len(units))
    names=[]
    for factor in range(4):
        for n,(target,source) in enumerate(units):
            col=factor*len(units)+n
            names.append([factor,target,source])
            for word,value in zip(base.WORDS,tensor):
                if value and word[factor]==source:
                    moved=list(word);moved[factor]=target
                    out[index[tuple(moved)],col]+=value
    return out,names

def prepare(tensor):
    words0=[word for word in base.WORDS if sum(WEIGHT[x] for x in word)==0]
    cuts=[]
    for left,right in [((0,1),(2,3)),((1,2),(3,0))]:
        cut,_=known.cut_data(tensor,POINT,left,right,words0,0,details=True)
        cut['left_tuple']=left;cut['right_tuple']=right
        cuts.append(cut)
    return cuts

def block(cuts,words,weight):
    pairweights=[WEIGHT[i//4]+WEIGHT[i%4] for i in range(16)]
    blocks=[];records=[]
    for cut in cuts:
        left,right=cut['left_tuple'],cut['right_tuple']
        rows=[i for i in range(16) if i not in cut['pivot_rows']]
        cols=[i for i in range(16) if i not in cut['pivot_cols']]
        active=[(i,j) for i,row in enumerate(rows) for j,col in enumerate(cols)
                if pairweights[row]+pairweights[col]==weight]
        u,v=cut['u'],cut['v']
        mat=sp.Matrix([[u[i,4*word[left[0]]+word[left[1]]]
                        *v[4*word[right[0]]+word[right[1]],j]
                       for word in words] for i,j in active])
        blocks.append(known.matrix_factor(mat))
        records.append({'left':list(left),'right':list(right),
                        'pivot_rows':cut['pivot_rows'],'pivot_cols':cut['pivot_cols'],
                        'pivot_determinant':cut['pivot_determinant'],
                        'active_rows':active})
    return blocks[0].col_join(blocks[1]),records

def rank(matrix):
    return DomainMatrix.from_Matrix(matrix).rank()

def analyze(tensor,cuts,weight):
    started=time.monotonic()
    words=[word for word in base.WORDS if sum(WEIGHT[x] for x in word)==weight]
    lin,cutrecords=block(cuts,words,weight)
    orb,units=orbit(tensor,words,weight)
    assert known.matrix_factor(lin*orb)==sp.zeros(lin.rows,orb.cols)
    orows=list(orb.subs(POINT).T.rref()[1])
    assert len(orows)==orb.cols
    omin=known.exact_det(orb[orows,:]) if orows else sp.Integer(1)
    assert omin.subs(POINT)!=0
    assert not omin.has(S,H)
    normal_cols=[i for i in range(len(words)) if i not in orows]
    normal=lin[:,normal_cols]
    assert normal.rows==normal.cols,normal.shape
    progress('weight',weight,'matrix',normal.shape,'orbit',orb.cols,'start determinant')
    det=known.exact_det(normal)
    intrinsic=sp.factor(det/omin)
    f,g,k=A**4-1,B**4-1,(A*B)**4-1
    expected_det={3:f*g/A**4,-3:f*g/B**4,
                  1:B**8*f*g/A**4,-1:-A**8*f*g/B**4,
                  2:-f*g*k/A**8,-2:-f*g*k/B**8}[weight]
    assert sp.factor(intrinsic-expected_det)==0
    progress('weight',weight,'determinant',str(intrinsic),
             'elapsed',round(time.monotonic()-started,2))
    num,den=sp.fraction(sp.factor(det))
    fac=sp.factor_list(num)[1]
    support=[(str(f),p) for f,p in fac if sp.expand(f).subs(POINT)==0]
    strata={
        'base':POINT,
        'a=-1,b=1;s,h generic':{A:-1,B:1},
        'a=-1;s,h,b generic':{A:-1},
        'b=1;s,h,a generic':{B:1},
        'ab=-1;s,h,a generic':{B:-1/A},
        'a=-1,b=1;h=0,s generic':{A:-1,B:1,H:0},
        'a=-1,b=1;s=0,h generic':{A:-1,B:1,S:0},
    }
    ranks={}
    for name,sub in strata.items():
        ranks[name]=rank(known.matrix_factor(normal.subs(sub)))
        progress('weight',weight,name,'rank',ranks[name])
    pivot_cols=list(normal.subs(POINT).rref()[1])
    pivot_rows=list(normal.subs(POINT)[:,pivot_cols].T.rref()[1])
    rem_rows=[i for i in range(normal.rows) if i not in pivot_rows]
    rem_cols=[j for j in range(normal.cols) if j not in pivot_cols]
    pivot=normal.extract(pivot_rows,pivot_cols)
    pivot_det=known.exact_det(pivot)
    assert pivot_det.subs(POINT)!=0
    assert not pivot_det.has(S,H)
    inverse=DomainMatrix.from_Matrix(pivot).to_field().inv().to_Matrix()
    solved=known.matrix_factor(inverse*normal.extract(pivot_rows,rem_cols))
    assert known.matrix_factor(pivot*solved-normal.extract(pivot_rows,rem_cols))==sp.zeros(len(pivot_rows),len(rem_cols))
    small=known.matrix_factor(normal.extract(rem_rows,rem_cols)-normal.extract(rem_rows,pivot_cols)*solved)
    q=A**2*B**2+1
    expected_small={
        3:sp.diag(-f/A,g/B),-3:sp.diag(f/A**3,-g/B**3),
        1:sp.diag(-f/A**3,A*g/(A*B**3-1)),
        -1:sp.diag(f/A,-g/B),
        2:sp.Matrix([[-f/A**3,0,-S*(A+B)*q/(A**4*B**3)],
                     [0,0,k/(A**3*B**3)],
                     [0,g/B,(A*B**3+1)*q/(A**3*B**3)]]),
        -2:sp.Matrix([[f/A,0,-S*q*(A**3*B+1)/(A**3*B**3)],
                      [0,0,k/(A**3*B**3)],
                      [0,-g/B**3,(A+B)*q/(A**3*B**4)]])}[weight]
    assert known.matrix_factor(small-expected_small)==sp.zeros(small.rows,small.cols)
    assert ranks['base']==normal.rows-small.rows
    assert ranks['a=-1,b=1;s,h generic']==ranks['base']
    assert ranks['a=-1;s,h,b generic']==normal.rows-1
    assert ranks['b=1;s,h,a generic']==normal.rows-1
    assert ranks['ab=-1;s,h,a generic']==normal.rows-int(abs(weight)==2)
    assert ranks['a=-1,b=1;h=0,s generic']==ranks['base']
    assert ranks['a=-1,b=1;s=0,h generic']==ranks['base']
    row_permutation=sp.eye(small.rows)
    left=sp.eye(small.rows)
    right=sp.eye(small.cols)
    split_operations={}
    if abs(weight)==2:
        row_permutation=sp.Matrix([[1,0,0],[0,0,1],[0,1,0]])
        x=S*q/(A**2*B**3*(A*A+1))
        z=-q/(A**3*B**2*(B*B+1))
        y=-S/(A*A*(A*B-1)) if weight==2 else -S*A*A/(A*B-1)
        w=B*B/(A*B-1) if weight==2 else 1/(B*B*(A*B-1))
        right[0,2],right[1,2]=-x,-z
        left[0,2],left[1,2]=-y,-w
        assert left.det()==right.det()==1
        for value in (x,z,y,w):
            denominator=sp.denom(sp.cancel(value))
            assert denominator.subs(POINT)!=0 and not denominator.has(S,H)
        split_operations={'column_coefficients':[str(x),str(z)],
                          'row_coefficients':[str(y),str(w)]}
    diagonal=known.matrix_factor(left*row_permutation*small*right)
    assert diagonal.is_diagonal()
    local_factors=[A+1,B-1]+([A*B+1] if abs(weight)==2 else [])
    diagonal_units=[sp.factor(diagonal[i,i]/local_factors[i]) for i in range(small.rows)]
    assert all(value.subs(POINT)!=0 and not value.has(S,H) for value in diagonal_units)
    normalized_left=sp.diag(*(1/value for value in diagonal_units))*left*row_permutation
    assert known.matrix_factor(normalized_left*small*right)==sp.diag(*local_factors)
    progress('weight',weight,'unit pivot',str(pivot_det),'small',str(small))
    result={
        'weight':weight,'word_dimension':len(words),'equation_dimension':lin.rows,
        'orbit_dimension':orb.cols,'normal_dimension':normal.rows,
        'orbit_units':units,'orbit_rows':orows,'orbit_minor':str(omin),
        'normal_columns':normal_cols,'cuts':cutrecords,
        'normal_determinant':str(det),'intrinsic_determinant':str(intrinsic),
        'local_support_factors':support,'denominator':str(den),'ranks':ranks,
        'words':[''.join(map(str,w)) for w in words],
        'normal_sparse':[[i,j,str(normal[i,j])] for i in range(normal.rows)
                         for j in range(normal.cols) if normal[i,j]],
        'unit_pivot_rows':pivot_rows,'unit_pivot_cols':pivot_cols,
        'unit_pivot_determinant':str(pivot_det),
        'remaining_rows':rem_rows,'remaining_cols':rem_cols,
        'small_schur_matrix':[[str(x) for x in small.row(i)] for i in range(small.rows)],
        'exact_splitting_operations':split_operations,
        'diagonal_unit_factors':list(map(str,diagonal_units)),
        'normalized_small_diagonal':list(map(str,local_factors)),
        'scope':'First derivative only, with a base-unit orbit complement; no full formal model asserted.'}
    return result

def main():
    global VERBOSE
    started=time.monotonic()
    parser=argparse.ArgumentParser()
    parser.add_argument('--weights',type=int,nargs='+',default=[3,-3,1,-1,2,-2])
    parser.add_argument('--output',type=Path)
    parser.add_argument('--verbose',action='store_true')
    args=parser.parse_args()
    VERBOSE=args.verbose
    tensor=known.ore_tensor(A,B,S,H)
    cuts=prepare(tensor)
    records=[]
    for weight in args.weights:
        records.append(analyze(tensor,cuts,weight))
    payload=json.dumps({'status':'PASS','weights':args.weights,'records':records},indent=2)+'\n'
    if args.output:args.output.write_text(payload)
    else:sys.stdout.write(payload)
    progress('PASS; runtime_seconds',round(time.monotonic()-started,3))

if __name__=='__main__':main()
