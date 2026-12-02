"""Exact kernel reconstruction from a short list of original pivot pairs.

2026-12-03 / v1. Pivot pairs are a reproducible certificate, not cached rows.
Every entry is rebuilt from the original operator. The determinant product,
all remaining zero rows, every full kernel identity, and all free coordinates
are verified. Callers must check that the determinant and free coordinates are
units on their parameter base before claiming uniform specialization.
"""
from __future__ import annotations
import sympy as sp


def prescribed_kernel(matrix, parameters, pivot_pairs):
    matrix=sp.Matrix(matrix)
    field=sp.QQ.frac_field(*parameters)
    rows={i:{j:field.from_sympy(x) for j,x in enumerate(row) if x}
          for i,row in enumerate(matrix.tolist())}
    rows={i:row for i,row in rows.items() if row}
    determinant=field.one
    pivots=[]
    for i,j in pivot_pairs:
        assert i in rows and j in rows[i], (i,j)
        value=rows[i][j]
        determinant*=value
        pivot={k:x/value for k,x in rows.pop(i).items() if k!=j}
        for index in list(rows):
            row=rows[index]
            if j not in row:
                continue
            scale=row.pop(j)
            for k,x in pivot.items():
                new=row.get(k,field.zero)-scale*x
                if new: row[k]=new
                else: row.pop(k,None)
            if not row: rows.pop(index)
        pivots.append((j,pivot))
    assert not rows, 'The prescribed pivot list does not exhaust the operator'
    columns=[j for j,_ in pivots]
    assert len(columns)==len(set(columns))
    free=[j for j in range(matrix.cols) if j not in columns]
    answer=[];free_values=[]
    for index in free:
        vector={index:field.one}
        for j,pivot in reversed(pivots):
            value=-sum((x*vector.get(k,field.zero) for k,x in pivot.items()),field.zero)
            if value: vector[j]=value
        denominator=field.one.denom
        for x in vector.values(): denominator=denominator.lcm(x.denom)
        row=[]
        for j in range(matrix.cols):
            x=vector.get(j)
            row.append(x.numer*denominator.exquo(x.denom) if x else denominator.ring.zero)
        content=denominator.ring.zero
        for x in row: content=content.gcd(x)
        assert content
        row=[x.exquo(content) for x in row]
        assert row[index] and all(not row[j] for j in free if j!=index)
        free_values.append(row[index].as_expr())
        answer.append([x.as_expr() for x in row])
    output=sp.Matrix(answer)
    ring=sp.QQ.poly_ring(*parameters)
    assert (matrix.to_DM().convert_to(ring)*output.T.to_DM().convert_to(ring)).is_zero_matrix
    assert len(pivots)+output.rows==matrix.cols
    assert all(not any(mon) for mon in determinant.denom)
    return output,dict(rank=len(pivots),determinant=field.to_sympy(determinant),
       free_columns=free,free_coordinates=free_values,
       rows=[i for i,j in pivot_pairs],columns=columns,
       original_operator_kernel_verified=True)
