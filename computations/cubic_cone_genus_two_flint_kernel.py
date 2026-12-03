"""Exact generic kernels using python-flint multivariate polynomial gcd.

2026-12-03 / v3. Input coefficients must be polynomials over QQ in the
listed parameters. No specialization or cached coefficient rows are read.
Every reconstructed polynomial kernel vector is checked against the entire
original operator. Distinguished free coordinates certify generic linear
independence. This does NOT certify independence after specialization.

Requires SymPy and python-flint. The sparse pivot selection agrees with the
small-complexity rule used by cubic_cone_genus_two_bivariate_kernel. Expanded
maximal determinants are deliberately not constructed: nonzero exact pivots
give the generic lower bound, and the verified kernel gives the upper bound.
"""
from __future__ import annotations

import time
import flint
import sympy as s


def fraction_class(context):
    """Reduced fractions in QQ(parameters), with monic denominators."""
    zero=context.constant(0)
    one=context.constant(1)

    class Fraction:
        __slots__=('numerator','denominator')

        def __init__(self,numerator,denominator=one):
            assert denominator
            if not numerator:
                self.numerator=zero
                self.denominator=one
            else:
                leading=denominator.leading_coefficient()
                self.numerator=numerator/leading
                self.denominator=denominator/leading

        def __bool__(self):
            return bool(self.numerator)

        def __neg__(self):
            return Fraction(-self.numerator,self.denominator)

        def __add__(self,other):
            if not other:return self
            if not self:return other
            if self.denominator==other.denominator:
                numerator=self.numerator+other.numerator
                if not numerator:return Fraction(zero)
                divisor=numerator.gcd(self.denominator)
                return Fraction(numerator/divisor,self.denominator/divisor)
            divisor=self.denominator.gcd(other.denominator)
            left=self.denominator/divisor
            right=other.denominator/divisor
            numerator=self.numerator*right+other.numerator*left
            if not numerator:return Fraction(zero)
            common=numerator.gcd(divisor)
            return Fraction(numerator/common,(self.denominator/common)*right)

        def __sub__(self,other):
            return self+(-other)

        def __mul__(self,other):
            if not self or not other:return Fraction(zero)
            left=self.numerator.gcd(other.denominator)
            right=other.numerator.gcd(self.denominator)
            return Fraction((self.numerator/left)*(other.numerator/right),
                            (self.denominator/right)*(other.denominator/left))

        def __truediv__(self,other):
            assert other
            if not self:return Fraction(zero)
            left=self.numerator.gcd(other.numerator)
            right=other.denominator.gcd(self.denominator)
            return Fraction((self.numerator/left)*(other.denominator/right),
                            (self.denominator/right)*(other.numerator/left))

    return Fraction


def sympy_to_flint(expression,parameters,context):
    return context.from_dict({mon:flint.fmpq(str(coefficient))
        for mon,coefficient in s.Poly(expression,*parameters,domain=s.QQ).terms()})


def flint_to_sympy(polynomial,parameters):
    return s.sympify(str(polynomial).replace('^','**'),
                     locals={str(x):x for x in parameters})


def normalize_on_columns(frame,columns,context):
    """Exact row reduction, then canonical primitive polynomial rows."""
    Fraction=fraction_class(context)
    zero=context.constant(0)
    one=context.constant(1)
    rows=[[Fraction(x) for x in row] for row in frame]
    for k,j in enumerate(columns):
        pivot=next(i for i in range(k,len(rows)) if rows[i][j])
        rows[k],rows[pivot]=rows[pivot],rows[k]
        value=rows[k][j]
        rows[k]=[x/value for x in rows[k]]
        for i in range(len(rows)):
            if i==k or not rows[i][j]:continue
            scale=rows[i][j]
            rows[i]=[x-scale*y for x,y in zip(rows[i],rows[k])]
    answer=[]
    for k,row in enumerate(rows):
        denominator=one
        for value in row:
            denominator*=value.denominator/denominator.gcd(value.denominator)
        polynomial=[value.numerator*(denominator/value.denominator) for value in row]
        content=zero
        for value in polynomial:content=content.gcd(value)
        assert content
        polynomial=[value/content for value in polynomial]
        leading=next(value.leading_coefficient() for value in polynomial if value)
        polynomial=[value/leading for value in polynomial]
        assert polynomial[columns[k]]
        assert all(not polynomial[j] for j in columns if j!=columns[k])
        answer.append(polynomial)
    return answer


def verify_original_operator(operator,frame,parameters,context):
    """Check every row after any change of polynomial kernel basis."""
    zero=context.constant(0)
    for row in operator.tolist():
        original={j:sympy_to_flint(x,parameters,context) for j,x in enumerate(row) if x}
        for vector in frame:
            total=zero
            for j,value in original.items():total+=value*vector[j]
            assert not total


def verify_quadratic_identity(frame,powers,pairs,coefficients,context):
    """Verify all coefficients of a stated quadratic relation among forms.

    powers lists the nondecreasing input-variable indices of each monomial,
    as returned by the original five-section relation_operator constructors.
    """
    zero=context.constant(0)
    number_of_variables=1+max(max(indices) for indices in powers)
    exponents=[tuple(indices.count(i) for i in range(number_of_variables))
               for indices in powers]
    polynomials=[{mon:value for mon,value in zip(exponents,row) if value}
                 for row in frame]
    total={}
    all_monomials=set()
    assert len(pairs)==len(coefficients) and any(coefficients)
    for (i,j),coefficient in zip(pairs,coefficients):
        product={}
        for left,a in polynomials[i].items():
            for right,b in polynomials[j].items():
                mon=tuple(x+y for x,y in zip(left,right))
                product[mon]=product.get(mon,zero)+a*b
        for mon,value in product.items():
            if value:
                all_monomials.add(mon)
                total[mon]=total.get(mon,zero)+coefficient*value
    assert all(not value for value in total.values())
    return len(all_monomials)


def polynomial_kernel_flint(matrix,parameters,*,certificate=None,verbose=False,
                            name='kernel',row_priority=None,native=False,
                            coefficient_context=None):
    """Return a polynomial row basis of the exact generic right kernel.

    By default return a SymPy Matrix. With native=True return
    (list_of_flint_rows, flint_context), which avoids conversion for a
    subsequent polynomial identity check. Parameter restrictions must be
    applied to the ORIGINAL matrix and its parameters before calling this.

    With coefficient_context supplied, matrix is a rectangular list of
    rows of native fmpq_mpoly coefficients in that context.  This uses the
    same elimination and original-row verification without a potentially
    very large native-polynomial/SymPy/native-polynomial round trip.
    """
    start=time.monotonic()
    parameters=tuple(parameters)
    assert parameters,'Use a rational matrix routine when no parameter remains'
    if coefficient_context is None:
        matrix=s.Matrix(matrix)
        nrows,ncols=matrix.shape
        context=flint.fmpq_mpoly_ctx.get(tuple(str(x) for x in parameters),'lex')
        original={i:{j:sympy_to_flint(x,parameters,context)
                     for j,x in enumerate(row) if x}
                  for i,row in enumerate(matrix.tolist())}
    else:
        context=coefficient_context
        assert tuple(map(str,context.gens()))==tuple(map(str,parameters))
        nrows=len(matrix)
        assert nrows
        ncols=len(matrix[0])
        assert all(len(row)==ncols for row in matrix)
        original={i:{j:x for j,x in enumerate(row) if x}
                  for i,row in enumerate(matrix)}
    zero=context.constant(0)
    one=context.constant(1)
    Fraction=fraction_class(context)
    priorities=([0]*nrows if row_priority is None else list(row_priority))
    assert len(priorities)==nrows
    original={i:row for i,row in original.items() if row}
    rows={i:{j:Fraction(p) for j,p in row.items()} for i,row in original.items()}
    columns={j:{i for i,row in rows.items() if j in row} for j in range(ncols)}
    columns={j:indices for j,indices in columns.items() if indices}
    pivots=[]
    pairs=[]
    while rows:
        choices=[]
        for i,row in rows.items():
            for j,value in row.items():
                choices.append((-priorities[i],
                    len(value.numerator)+len(value.denominator),
                    (len(row)-1)*(len(columns[j])-1),
                    len(row)+len(columns[j]),i,j))
        *_,i,j=min(choices)
        value=rows[i][j]
        assert value
        pivot={k:x/value for k,x in rows[i].items() if k!=j}
        for index in list(columns[j]):
            if index==i:continue
            scale=rows[index].pop(j)
            for k,x in pivot.items():
                new=rows[index].get(k,Fraction(zero))-scale*x
                if new:
                    rows[index][k]=new
                    columns.setdefault(k,set()).add(index)
                else:
                    rows[index].pop(k,None)
                    columns[k].discard(index)
            if not rows[index]:rows.pop(index)
        for k in rows[i]:columns[k].discard(i)
        rows.pop(i)
        columns.pop(j)
        columns={k:indices for k,indices in columns.items() if indices}
        pivots.append((j,pivot))
        pairs.append((i,j))
        if verbose and len(pivots)%10==0:
            print(name,'pivots',len(pivots),'remaining',len(rows),len(columns),
                  'seconds',round(time.monotonic()-start,3),flush=True)
    pivot_columns={j for j,_ in pivots}
    assert len(pivot_columns)==len(pivots)
    free=[j for j in range(ncols) if j not in pivot_columns]
    answer=[]
    free_values=[]
    for index in free:
        vector={index:Fraction(one)}
        for j,pivot in reversed(pivots):
            value=Fraction(zero)
            for k,x in pivot.items():
                value=value-x*vector.get(k,Fraction(zero))
            if value:vector[j]=value
        denominator=one
        for value in vector.values():
            denominator*=value.denominator/denominator.gcd(value.denominator)
        row=[vector[j].numerator*(denominator/vector[j].denominator)
             if j in vector else zero for j in range(ncols)]
        content=zero
        for value in row:content=content.gcd(value)
        assert content
        row=[value/content for value in row]
        leading=next(value.leading_coefficient() for value in row if value)
        row=[value/leading for value in row]
        assert row[index] and all(not row[j] for j in free if j!=index)
        for original_row in original.values():
            value=zero
            for j,coefficient in original_row.items():value+=coefficient*row[j]
            assert not value,'Original polynomial kernel identity failed'
        answer.append(row)
        free_values.append(row[index])
    assert len(answer)+len(pivots)==ncols
    if certificate is not None:
        certificate.update(rank=len(pivots),pivot_pairs=pairs,
            free_columns=free,
            free_coordinates=[flint_to_sympy(x,parameters) for x in free_values],
            original_operator_kernel_verified=True,
            generic_kernel_verified=True,
            all_parameter_frame_independence_claimed=False)
    if verbose:
        print(name,'rank',len(pivots),'nullity',len(answer),
              'seconds',round(time.monotonic()-start,3),flush=True)
    if native:return answer,context
    return (s.Matrix([[flint_to_sympy(x,parameters) for x in row] for row in answer])
            if answer else s.zeros(0,ncols))
