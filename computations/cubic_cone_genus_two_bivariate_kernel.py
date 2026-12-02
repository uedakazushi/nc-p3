"""Sparse exact kernels over a rational function field.

2026-12-03 / v2. Requires Python 3 and SymPy (python-flint accelerates
rational arithmetic). The moving-jet scalar and Jordan computations use
QQ(lambda,a); parameters are supplied explicitly, and an optional exact
coefficient field permits algebraic extensions such as QQ(sqrt(2)). No specialization or
scratch cache is used to infer an upper rank bound.

Greedy sparse Gaussian elimination chooses a pivot with a small rational
function first, then small fill. Back substitution clears denominators
and removes the polynomial content of each vector. The returned rows
are checked against the entire original matrix, and their distinguished
free coordinates certify independence over the function field. This
certifies a generic kernel only; callers must separately control every
denominator, frame degeneration and special fibre used in a family claim.
"""
from __future__ import annotations

import time
import sympy as s


def polynomial_kernel(matrix, parameters, *, verbose=False, name="kernel",
                      certificate=None, coefficient_field=s.QQ,
                      row_priority=None):
    """Return a polynomial row basis of the exact generic right kernel.

    row_priority optionally orders original row blocks, highest priority first;
    the default preserves the original pivot order exactly.
    The rows need not stay independent after specialization. In particular,
    polynomial contents and parameter-dependent pivots must not be silently
    discarded in a claim about every parameter.
    """
    matrix=s.Matrix(matrix)
    # Optional block order, for example descending source U-degree.
    # A constant zero prefix preserves the exact previous default order.
    priorities=([0]*matrix.rows if row_priority is None else list(row_priority))
    if len(priorities)!=matrix.rows:
        raise ValueError("row_priority must have one entry per original row")
    domain=coefficient_field.frac_field(*parameters)
    rows={i:{j:domain.from_sympy(z) for j,z in enumerate(row) if z}
          for i,row in enumerate(matrix.tolist())}
    rows={i:r for i,r in rows.items() if r}
    cols={j:set(i for i,r in rows.items() if j in r)
          for j in range(matrix.cols)}
    cols={j:v for j,v in cols.items() if v}
    pivots=[]
    selected_rows=[]
    determinant=domain.one
    start=time.monotonic()
    while rows:
        candidates=[]
        for i,row in rows.items():
            for j,value in row.items():
                complexity=len(value.numer)+len(value.denom)
                candidates.append((-priorities[i],complexity,
                    (len(row)-1)*(len(cols[j])-1),
                    len(row)+len(cols[j]),i,j))
        _,_,_,_,i,j=min(candidates)
        pivot_value=rows[i][j]
        determinant*=pivot_value
        selected_rows.append(i)
        pivot={k:value/pivot_value for k,value in rows[i].items() if k!=j}
        for h in list(cols[j]):
            if h==i:
                continue
            scale=rows[h].pop(j)
            for k,value in pivot.items():
                new=rows[h].get(k,domain.zero)-scale*value
                if new:
                    rows[h][k]=new
                    cols.setdefault(k,set()).add(h)
                else:
                    rows[h].pop(k,None)
                    cols[k].discard(h)
            if not rows[h]:
                rows.pop(h)
        for k in rows[i]:
            cols[k].discard(i)
        rows.pop(i)
        cols.pop(j)
        cols={k:v for k,v in cols.items() if v}
        pivots.append((j,pivot))
        if verbose and len(pivots)%10==0:
            print(name,"pivots",len(pivots),"remaining",len(rows),len(cols),
                  "seconds",round(time.monotonic()-start,3),flush=True)
    pivot_columns={j for j,_ in pivots}
    free_columns=[j for j in range(matrix.cols) if j not in pivot_columns]
    answer=[]
    free_coordinates=[]
    for free in free_columns:
        vector={free:domain.one}
        for j,pivot in reversed(pivots):
            value=-sum((coefficient*vector.get(k,domain.zero)
                        for k,coefficient in pivot.items()),domain.zero)
            if value:
                vector[j]=value
        denominator=domain.one.denom
        for value in vector.values():
            denominator=denominator.lcm(value.denom)
        polynomial=[]
        for j in range(matrix.cols):
            value=vector.get(j)
            polynomial.append(value.numer*denominator.exquo(value.denom)
                              if value else denominator.ring.zero)
        content=denominator.ring.zero
        for value in polynomial:
            content=content.gcd(value)
        assert content
        polynomial=[value.exquo(content) for value in polynomial]
        assert polynomial[free]
        assert all(not polynomial[j] for j in free_columns if j!=free)
        free_coordinates.append(polynomial[free].as_expr())
        answer.append([value.as_expr() for value in polynomial])
    output=s.Matrix(answer) if answer else s.zeros(0,matrix.cols)
    polynomial_domain=coefficient_field.poly_ring(*parameters)
    left=matrix.to_DM().convert_to(polynomial_domain)
    right=output.T.to_DM().convert_to(polynomial_domain)
    assert (left*right).is_zero_matrix
    assert output.rows+len(pivots)==matrix.cols
    # The selected rows and columns are ordered by their pivot times.
    # Gaussian elimination changes this square submatrix by determinant-one
    # row operations, so its determinant is the product of pivot values.
    assert all(not any(m) for m in determinant.denom)
    for value in free_coordinates:
        quotient=determinant/domain.from_sympy(value)
        # Cramer's rule predicts this divisibility.  Its exact check also
        # ensures the polynomial kernel frame survives wherever the
        # indicated original maximal minor is nonzero.
        assert all(not any(m) for m in quotient.denom)
    if certificate is not None:
        certificate.update(rank=len(pivots),rows=selected_rows,
            columns=[j for j,_ in pivots],
            determinant=domain.to_sympy(determinant),
            free_columns=free_columns,free_coordinates=free_coordinates,
            generic_kernel_verified=True,
            frame_independent_on_nonzero_minor=True)
    if verbose:
        print(name,"rank",len(pivots),"nullity",output.rows,
              "seconds",round(time.monotonic()-start,3),flush=True)
    return output
