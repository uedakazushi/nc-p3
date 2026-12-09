#!/usr/bin/env python3
"""Universal inner-Ore contraction and cubic-potential component arguments.

No external coefficient table.  Quantum identities use the exact rational
function field in all ten parameters. Potential identities use Q in the full
cubic and symmetric-matrix coefficients. All-degree statements are proved
structurally in sections/ore_component_limits.tex.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, permutations, product
import json
import sympy as sp
from sympy.polys.fields import field


def quantum_contraction():
    K,e,m01,m02,m12,n0,n1,n2,c0,c1,c2 = field(
        'e,m01,m02,m12,n0,n1,n2,c0,c1,c2',sp.QQ)
    ns,cs=[n0,n1,n2],[c0,c1,c2]
    ms={(0,1):m01,(0,2):m02,(1,2):m12}
    rules={(j,i):{(i,j):1+e*v} for (i,j),v in ms.items()}
    q={(i,i):K.one for i in range(3)}
    for (i,j),v in ms.items():q[j,i]=1+e*v;q[i,j]=1/q[j,i]
    for i in range(3):
        rules[3,i]={(i,3):1+e*ns[i]}
        for j in range(3):rules[3,i][i,j]=cs[j]*(q[j,i]-1-e*ns[i])/e
    def clean(p):return {w:v for w,v in p.items() if v}
    @lru_cache(None)
    def normal(word):
        for pos in range(len(word)-1):
            pair=word[pos:pos+2]
            if pair in rules:
                out=defaultdict(lambda:K.zero)
                for replacement,v in rules[pair].items():
                    for nw,w in normal(word[:pos]+replacement+word[pos+2:]).items():out[nw]+=v*w
                return clean(out)
        return {word:K.one}
    def reduce(p):
        out=defaultdict(lambda:K.zero)
        for word,v in p.items():
            for nw,w in normal(word).items():out[nw]+=v*w
        return clean(out)
    for i,j,k in combinations(range(4),3):
        left={pair+(i,):v for pair,v in rules[k,j].items()}
        right={(k,)+pair:v for pair,v in rules[j,i].items()}
        assert reduce(left)==reduce(right)
    ee=sp.Symbol('e')
    for replacements in rules.values():
        for v in replacements.values():
            den=sp.denom(v.as_expr())
            assert sp.expand(den.subs(ee,0))!=0
            # In fact all denominators specialize to nonzero rational constants.
            assert den.subs(ee,0).is_number
    for i,j in product(range(3),repeat=2):
        signed=K.zero if i==j else (ms[i,j] if i<j else -ms[j,i])
        value=rules[3,i][i,j].as_expr().subs(ee,0)
        assert sp.expand(value-(cs[j]*(signed-ns[i])).as_expr())==0
    return {'four_PBW_ambiguities':'PASS','regular_at_e_zero':'all coefficients',
            'special_derivation':'x_i sum_j c_j(m_ji-n_i)x_j'}


def symmetric_tensor(polynomial,variables):
    out=defaultdict(lambda:sp.S.Zero)
    for powers,coefficient in sp.Poly(polynomial,*variables).terms():
        word=tuple(i for i,n in enumerate(powers) for _ in range(n))
        orbit=set(permutations(word))
        for w in orbit:out[w]+=coefficient/len(orbit)
    return dict(out)


def potential_identities():
    xyz=sp.symbols('x y z');x,y,z=xyz
    monomials=[x**i*y**j*z**(3-i-j) for i in range(4) for j in range(4-i)]
    coeffs=sp.symbols('f0:10')
    f=sum(a*b for a,b in zip(coeffs,monomials))
    kappa=sp.Symbol('kappa')
    relations=[]
    for i,j,k in ((0,1,2),(1,2,0),(2,0,1)):
        row=defaultdict(lambda:sp.S.Zero,{(j,k):kappa,(k,j):-kappa})
        for word,v in symmetric_tensor(sp.diff(f,xyz[i]),xyz).items():row[word]-=v
        relations.append(dict(row))
    left=defaultdict(lambda:sp.S.Zero);right=defaultdict(lambda:sp.S.Zero)
    for i,r in enumerate(relations):
        for word,v in r.items():left[(i,)+word]+=v;right[word+(i,)]+=v
    assert all(sp.expand(left[w]-right[w])==0 for w in product(range(3),repeat=3))
    p,q=sp.symbols('p q');squares=sp.symbols('s0:3')
    fsq=-(p+q)*x*y*z-sum(a*b**3/3 for a,b in zip(squares,xyz))
    substitution={kappa:(p-q)/2,**{a:sp.Poly(fsq,*xyz).coeff_monomial(m)
                                  for a,m in zip(coeffs,monomials)}}
    for i,j,k in ((0,1,2),(1,2,0),(2,0,1)):
        expected={(j,k):p,(k,j):q,(i,i):squares[i]}
        for word in product(range(3),repeat=2):
            assert sp.expand(relations[i].get(word,0).subs(substitution)
                             -expected.get(word,0))==0
    m=sp.Matrix(3,3,lambda i,j:sp.Symbol('m'+str(min(i,j))+str(max(i,j))))
    assert m==m.T
    bg=sp.zeros(3)
    for i,j in product(range(3),repeat=2):bg[j,i]+=m[i,j];bg[i,j]-=m[i,j]
    assert bg==sp.zeros(3)
    # Dominance of SL3 times the Hesse pencil: exact ten-dimensional Jacobian.
    f0=x**3+y**3+z**3
    directions=[3*xyz[i]**2*xyz[j] for i,j in product(range(3),repeat=2) if i!=j]
    directions += [3*x**3-3*z**3,3*y**3-3*z**3,f0,x*y*z]
    jac=sp.Matrix([[sp.Poly(v,*xyz).coeff_monomial(monomial) for v in directions]
                   for monomial in monomials])
    determinant=jac.det();assert determinant!=0
    return {'all_eleven_cyclic_coefficients_identity':'PASS',
            'independent_three_square_substitution':'PASS',
            'symmetric_PBW_matrix_identity':'PASS','Hesse_dominance_Jacobian_det':str(determinant)}


def linear_field_identities():
    x,y,b=sp.symbols('x y b')
    A,B,lam,mu=sp.symbols('A B lambda mu')
    xs=[x,y,b];cs=[A,B,0];ns=[-lam,-mu,0]
    skew=sp.Matrix([[0,0,-2*lam-mu],[0,0,-lam-2*mu],
                    [2*lam+mu,lam+2*mu,0]])
    special=[xs[i]*sum(cs[j]*(skew[j,i]-ns[i])*xs[j] for j in range(3))
             for i in range(3)]
    target=[lam*x*(A*x+B*y),mu*y*(A*x+B*y),
            -b*(A*(2*lam+mu)*x+B*(lam+2*mu)*y)]
    assert all(sp.expand(v-w)==0 for v,w in zip(special,target))
    K,e,q,a,beta,gamma=field('e,q,alpha,beta,gamma',sp.QQ)
    params=[a,beta,gamma]
    rules={(1,0):{(0,1):K.one},(2,0):{(0,2):K.one},(2,1):{(1,2):q}}
    for i,c in enumerate(params):rules[3,i]={(i,3):1-e*c,(0,i):c}
    @lru_cache(None)
    def normal(word):
        for pos in range(len(word)-1):
            if word[pos:pos+2] in rules:
                out=defaultdict(lambda:K.zero)
                for replacement,c in rules[word[pos:pos+2]].items():
                    for w,v in normal(word[:pos]+replacement+word[pos+2:]).items():out[w]+=c*v
                return {w:v for w,v in out.items() if v}
        return {word:K.one}
    def reduce(poly):
        out=defaultdict(lambda:K.zero)
        for word,c in poly.items():
            for w,v in normal(word).items():out[w]+=c*v
        return {w:v for w,v in out.items() if v}
    for i,j,k in combinations(range(4),3):
        assert reduce({pair+(i,):c for pair,c in rules[k,j].items()}) == \
               reduce({(k,)+pair:c for pair,c in rules[j,i].items()})
    for i,c in enumerate(params):
        # z' = z-x/e: subtracting the inner term removes exactly the correction.
        assert c-(1-(1-e*c))/e==0
    return {'binary_linear_field_to_inner_limit':'PASS',
            'quantum_Euler_all_four_ambiguities':'PASS',
            'quantum_Euler_inner_change':'PASS'}


def binary_quadratic_field_identities():
    x,y,c=sp.symbols('x y c')
    a,b,d,e,f=sp.symbols('alpha beta delta epsilon zeta')
    gamma=a-b+d
    mu01,mu02,mu12=b-a,-e,-f
    matrix=sp.Matrix([[0,-mu01,-mu02],[mu01,0,-mu12],[mu02,mu12,0]])
    variables=[x,y,c];weights=[1,1,0];nu=[-a,-d,0]
    actual=[variables[i]*sum(weights[j]*(matrix[j,i]-nu[i])*variables[j]
                            for j in range(3)) for i in range(3)]
    expected=[x*(a*x+b*y),y*(gamma*x+d*y),c*(e*x+f*y)]
    assert all(sp.expand(u-v)==0 for u,v in zip(actual,expected))
    assert sp.expand((expected[0]+expected[1]).subs(y,-x))==0
    # Binary cubic yF(x)-xF(y) at F=(x^2,y^2): coefficients (0,1,-1,0).
    A,B,C,D=map(sp.Integer,(0,1,-1,0))
    discriminant=B*B*C*C-4*A*C**3-4*B**3*D-27*A*A*D*D+18*A*B*C*D
    assert discriminant==1
    return {'three_invariant_line_normal_form':'PASS',
            'inner_contraction_parameter_identity':'PASS',
            'nonempty_dense_three_line_chart_discriminant':1}


def matrix_ore_contractions():
    """Two universal Laurent-polynomial families, including r=-1 and r=1.

    All ambiguities and all six generic change-of-generator identities are
    checked over Q(r,kappa,alpha,beta,h,F0,F1,F2), not at sample values.
    """
    K,r,k,a,b,h,F0,F1,F2=field('r,kappa,alpha,beta,h,F0,F1,F2',sp.QQ)

    def reducer(rules):
        @lru_cache(None)
        def normal(word):
            for pos in range(len(word)-1):
                pair=word[pos:pos+2]
                if pair in rules:
                    out=defaultdict(lambda:K.zero)
                    for replacement,c in rules[pair].items():
                        for w,v in normal(word[:pos]+replacement+word[pos+2:]).items():
                            out[w]+=c*v
                    return {w:v for w,v in out.items() if v}
            return {word:K.one}
        def reduce(poly):
            out=defaultdict(lambda:K.zero)
            for word,c in poly.items():
                for w,v in normal(word).items():out[w]+=c*v
            return {w:v for w,v in out.items() if v}
        return reduce

    def old_rules(f):
        terms=f if isinstance(f,dict) else {(1,1):f}
        return {(1,0):{(0,1):K.one},(2,0):{(0,2):1/r},
                (2,1):{(1,2):r},(3,0):{(0,3):r},
                (3,1):{(1,3):1/r},(3,2):{(2,3):K.one,**terms}}

    quadratic={(0,0):F0,(0,1):F1,(1,1):F2}
    J=old_rules(quadratic)
    J[3,0][0,2]=k*(1-r)/r
    J[3,1][1,2]=k*(r-1)/r
    C=-a*k/r-b
    U={(1,0):{(0,1):K.one},
       (2,0):{(0,2):1/r,(0,1):k/r},
       (2,1):{(1,2):r,(1,1):-k},
       (3,0):{(0,3):r,(0,2):-a*(r+1)/r,(0,1):C},
       (3,1):{(1,3):1/r,(1,2):a*(r+1)/r,(1,1):(b-a*k)/r},
       (3,2):{(2,3):K.one,(1,3):-k/r,(1,2):C,(1,1):h}}
    e=r-1;B=2*a*k+b*e
    f=h-k*B/(r*e**2)+k*C/e
    changes=[([{0:K.one},{1:K.one},{2:K.one},{3:K.one,2:k/(r+1)}],J,quadratic),
             ([{0:K.one},{1:K.one},{2:K.one,1:k/e},
               {3:K.one,2:a/e,1:B/e**2}],U,f)]
    results=[]
    for change,rules,old_f in changes:
        reduce=reducer(rules)
        for i,j,l in combinations(range(4),3):
            assert reduce({pair+(i,):v for pair,v in rules[l,j].items()}) == \
                   reduce({(l,)+pair:v for pair,v in rules[j,i].items()})
        old_reduce=reducer(old_rules(old_f))
        def expand_pair(pair):
            return {(i,j):u*v for i,u in change[pair[0]].items()
                    for j,v in change[pair[1]].items()}
        for pair,replacements in rules.items():
            error=defaultdict(lambda:K.zero,expand_pair(pair))
            for replacement,c in replacements.items():
                for w,v in expand_pair(replacement).items():error[w]-=c*v
            assert old_reduce(error)=={}
        # Only r is inverted in the final family; the contraction changes may
        # have poles at r=+/-1, but the relations themselves do not.
        for replacements in rules.values():
            for c in replacements.values():
                denominator=sp.denom(c.as_expr())
                den_poly=sp.Poly(denominator,*map(sp.Symbol,
                    ['r','kappa','alpha','beta','h','F0','F1','F2']))
                assert len(den_poly.monoms())==1
                assert all(n==0 for n in den_poly.monoms()[0][1:])
                assert denominator.subs(sp.Symbol('r'),1).is_number
                assert denominator.subs(sp.Symbol('r'),-1).is_number
                assert denominator.subs(sp.Symbol('r'),1)!=0
                assert denominator.subs(sp.Symbol('r'),-1)!=0
        results.append({'four_complete_PBW_ambiguities':'PASS',
                        'six_generic_change_identities':'PASS',
                        'coefficient_ring':'Q[r,r^-1,kappa,alpha,beta,h,F0,F1,F2]'})
    return dict(zip(('minus_one_contraction','plus_one_contraction'),results))


if __name__=='__main__':
    print(json.dumps({'quantum':quantum_contraction(),'potential':potential_identities(),
                      'linear_fields':linear_field_identities(),
                      'binary_quadratic_fields':binary_quadratic_field_identities(),
                      'matrix_ore_contractions':matrix_ore_contractions(),
                      'status':'PASS'},indent=2))
