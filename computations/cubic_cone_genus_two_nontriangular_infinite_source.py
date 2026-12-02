#!/usr/bin/env python3
"""Exact source-generator certificate for one finite root and one infinity.

Scope: char 0, node r*tau*(r-tau)!=0; cusp r=1, tau*(tau-1)!=0.
The joint upper-right coefficient is 1.  The finite root h is arbitrary.
This file does NOT cover double infinity and does NOT assume that a generic
relation frame remains complete after specialization.  The certificate uses
four polynomial original linear relations and selected original quadratics.
The all-degree evaluation-line lemma then gives exact mu(Pa)=3.

Run from computations, or add the repository computations directory to PYTHONPATH.
No pickle, numerical sample, generic kernel calculation, or external CAS is used.
"""
import argparse
from itertools import combinations_with_replacement
import json
from pathlib import Path
import sympy as s
import cubic_cone_genus_two_ramified_triangular_infinite as tri

r,tau,u,v,w,h=tri.r,tri.tau,tri.u,tri.v,tri.w,tri.h
a,b,c,d,e=s.symbols('a b c d e')
VARIABLES=(a,b,c,d,e)


def model(kind='node',branch=None):
    raw=tri.general_model(kind,False,verify=True)
    substitution={tri.UPPER_RIGHT:1}
    if kind=='node':substitution[v]=u*w-r/tau
    elif kind=='cusp':substitution[w]=1/r-1/tau-u
    else:raise ValueError(kind)
    inputs=[s.factor(g.subs(substitution,simultaneous=True)) for g in raw['inputs']]
    kernel=raw['old_kernel']
    if kind=='cusp':
        inputs=[s.factor(g.subs(r,1)) for g in inputs]
        kernel=[s.factor(k.subs(r,1)) for k in kernel]
        theta=1-1/tau;B=u-theta
        if branch==1:substitution={u:theta,v:h*(tau-1)/tau**3}
        elif branch==2:substitution={v:-u*B,h:tau**2*B}
        elif branch is None:substitution={}
        else:raise ValueError(branch)
        inputs=[s.factor(g.subs(substitution,simultaneous=True)) for g in inputs]
    elif branch is not None:raise ValueError(branch)
    parameters=tuple(sorted(set().union(*(g.free_symbols for g in inputs))-
                            set(raw['source_variables']),key=s.default_sort_key))
    return dict(raw,inputs=inputs,old_kernel=kernel,parameters=parameters,branch=branch)


def linear_relations(kind):
    """Four independent original linear columns, in the original kappa basis."""
    if kind=='node':
        return s.Matrix([[b*r*tau**2 - c*tau*(r**3 + r**2*tau - 1) + d*r*tau*(r - tau*u) - e*r**2*tau*(r*u - r*w + r - tau*u**2 + tau*w**2 - tau*w), e*(h*r - h*tau - r*tau*u + r*tau - tau**2*w), -e*r**2*tau**2, -e*tau], [a*r**2*tau + e*r**2*tau*w*(w - 1), c*tau + e*tau*w, e*r**2*tau, 0], [a*r*tau*(r**3 - 2) + b*r**2*tau*(r - tau*u) - c*r*(r**3*tau*u - r**2*tau**2*u**2 + r**2*tau**2*u + r**2*tau**2*w**2 - 2*r**2*tau**2*w + r**2*tau**2 - r*tau**3*u**2 + r*tau**3*w**2 - 2*r*tau**3*w + r*tau**3 - r + tau*u) + d*r**2*tau**2*w*(w - 1) + e*r**2*(h*r**2*w - h*r**2 - h*tau**2*w + h*tau**2 + r**2*tau - r*tau**2*u*w - r*tau**2*u + tau**3*u**2*w - tau**3*w**3 + tau**3*w**2 - w + 1), b*r*tau + c*(h*r**2 - h*tau**2 - r**2*tau*u - r*tau**2*u - r*tau**2*w + r*tau**2 - tau**3*w) + d*(-h*r + h*tau + tau**2*w) + e*(h*r**2 + h*r*tau*w - h*r*tau - h*tau**2*w + r**2*tau - r*tau**2*u*w - tau**3*w**2 - 1), -c*tau**2*(r**3 + r**2*tau - 1) + d*r**2*tau**2 + e*(h*r - h*tau - r**2*tau**3*w - r*tau*u), -c*tau**2 - e*h*(r - tau)], [-a*tau*(2*r**3 - 1) - d*r**2*tau*(w - 1) + e*r**2*(r**2 - r*tau*u*w - r*tau*u + tau**2*u**2*w - tau**2*w**3 + 2*tau**2*w**2 - tau**2*w), -d*tau + e*(h*r*w - h*r - h*tau*w + h*tau + r**2 - r*tau*u*w - tau**2*w**2 + tau**2*w), b*r*tau**2 - d*r*tau**2*u - e*r**2*tau**2*(w - 1), c*tau]])
    if kind=='cusp':
        return s.Matrix([[b*tau**7 + 2*c*tau**6 - d*tau**6*(tau*u - tau + 1), 0, 0, -e*tau**2], [a*tau**6 + c*tau**6*(tau*u - tau + 1) + e*tau**3*(-h*tau**2*u + h*tau**2 + h*tau*u - 2*h*tau + h + tau**3*u**2 - 2*tau**3*u + tau**3*v + tau**3 + 2*tau**2*u - 2*tau**2 + tau), c*tau**6 - e*tau**3*(h*tau - h + tau**2*u + tau**2), -e*tau**3, 0], [-3*a*tau**6 + c*tau**3*(tau*u - tau + 1)*(h*tau - h + tau**3*u**2 - 2*tau**3*u + tau**3*v + tau**3 + 2*tau**2*u - 2*tau**2) + d*tau**5*(tau**2*u**2 - 2*tau**2*u + tau**2*v + tau**2 + 2*tau*u - 2*tau + 1) - e*(h*tau - h + tau**2*u - tau**2)*(h*tau**2*u - h*tau**2 - h*tau*u + 2*h*tau - h + tau**4*u**3 - 3*tau**4*u**2 + tau**4*u*v + 3*tau**4*u - tau**4*v - tau**4 + 2*tau**3*u**2 - 4*tau**3*u + 2*tau**3 + tau**2*u - tau**2), b*tau**6 - c*tau**3*(-h*tau + h + tau**3*u**2 + tau**3*v - tau**3) - d*tau**6*(u + 1) + e*(h*tau - h + tau**2*u - tau**2)*(-h*tau + h + tau**3*u**2 + tau**3*v - tau**3), 2*c*tau**4 - d*tau**4 + e*(-2*h*tau**2 + h*tau + h + tau**3*u**2 - 2*tau**3*u + tau**3*v + tau**3), -c*tau**3 + e*h*(tau - 1)], [2*a*tau**6 + d*tau**3*(h*tau**2*u - h*tau**2 - h*tau*u + 2*h*tau - h + tau**4*u**3 - 3*tau**4*u**2 + tau**4*u*v + 3*tau**4*u - tau**4*v - tau**4 + 2*tau**3*u**2 - 4*tau**3*u + 2*tau**3 + tau**2*u - tau**2), -d*tau**3*(-h*tau + h + tau**3*u**2 + tau**3*v - tau**3), b*tau**4 - d*tau**4*(u - 1), c*tau**2]])
    raise ValueError(kind)


def quadratic_witness(kind,branch=None):
    if kind=='node' and branch is None:
        return s.Matrix([[-a*e*r**2*tau**2*(h*r**3 - h*r*tau**2 + 2*r**3*tau*u + r**2*tau**2 + r*tau**3*u**2 - r*tau**3*w - r - tau*u - tau) + b*d*r**2*tau**4 + c**2*r*tau**3*(r + tau) - c*e*tau*(r**5*tau**2 + 2*r**4*tau**3*u**2 + 2*r**4*tau**3 + 2*r**3*tau**4*u**2 + r**3*tau**4 + 3*r**3*tau*u + r**2*tau**2*u - r*tau**3*u**2 - 3*r*tau**3*w - r - tau*u) - d**2*r**2*tau**4*u - e**2*r*tau**2*(2*h*r**4*u**2 - 2*h*r**4*u + h*r**4*w + h*r**4 + 2*h*r**3*tau*u**2*w - h*r**3*tau*u**2 + 2*h*r**3*tau*u - h*r**3*tau*w - 2*h*r**2*tau**2*u**2*w - h*r**2*tau**2*u**2 - h*r**2*tau**2 - h*r*u**2 - 2*h*r*w + h*tau*u**2 + 2*h*tau*w + r**4*tau*u**3 + 2*r**4*tau*u**2 - r**4*tau*u*w - 2*r**4*tau*u - r**4*tau - 2*r**3*tau**2*u**3*w + r**3*tau**2*u**3 + 2*r**3*tau**2*u**2*w - r**3*tau**2*u**2 + 2*r**3*tau**2*u*w - 3*r**3*tau**2*u + r**3*tau**2*w - r**2*tau**3*u**2*w**2 + r**2*tau**3*u**2*w + r**2*tau**3*w - r**2*u**2 + 2*r*tau*u*w + r*tau*u - tau**2*u**2*w - tau**2*w**2)], [a*e*r**3*tau**3*(r + tau*u**2) + b*e*r**3*tau**3*u + c*e*r**3*tau**3*(2*r*u - r*w - 2*tau*u**2*w + tau*u**2) - e**2*r**3*tau**2*(r - tau*u*w)*(r - tau*u*w + tau*u)], [-a*b*r**5*tau**3 - a*c*r**2*tau**2*(h*r**4 + h*r**3*tau - h*r**2*tau**2 - h*r*tau**3 + 2*r**4*tau*u + 2*r**3*tau**2*u + r**3*tau**2 + r**2*tau**3*u**2 - r**2*tau**3*w + r**2*tau**3 - r**2 + r*tau**4*u**2 - r*tau**4*w - r*tau*u + r*tau - tau**2*u - tau**2) + a*d*r**2*tau**2*(h*r**3 - h*r*tau**2 + 3*r**3*tau*u + r**2*tau**2 + r*tau**3*u**2 - r*tau**3*w - r - tau*u) + a*e*r*tau*(-h*r**4*tau**2*w + h*r**2*tau**4*w + 3*h*r**2*tau - 3*h*r*tau**2 + r**4*tau**3*u**2 - 2*r**4*tau**3*u*w - r**3*tau**4*w + 6*r**3*tau*u - r**2*tau**5*u**2*w + r**2*tau**5*w**2 + r**2*tau**2*w + r*tau**3*u*w - 2*r*tau**3*w - 2*r - 2*tau*u) + b**2*r**3*tau**4 + b*e*r**2*tau*(3*h*r**3*tau*u - 3*h*r*tau**3*u - h*r + h*tau + r**3*tau**2*u**2 + 2*r**3*tau**2*u - r**3*tau**2*w - 2*r**2*tau**3*u**2*w + r**2*tau**3*u**2 + r**2*tau**3 - 3*r*tau**4*u*w - r*tau*u - tau**2*u**2 + tau**2*w) - c**2*tau**2*(r**5*tau**2*u**2 + r**5*tau**2 + 2*r**4*tau**3*u**2 + 2*r**4*tau**3 + r**3*tau**4*u**2 + r**3*tau**4 - 2*r**3*tau*u - r**2*tau**2*u**2 - 2*r**2*tau**2*u - r**2*tau**2*w - r*tau**3*u**2 - r*tau**3*w + r + tau*u) + c*e*(-2*h*r**6*tau**2*u**2 + 2*h*r**6*tau**2*u - h*r**6*tau**2*w - h*r**6*tau**2 - 2*h*r**5*tau**3*u**2*w - h*r**5*tau**3*u**2 - h*r**5*tau**3 + 2*h*r**4*tau**4*u**2 - 2*h*r**4*tau**4*u + h*r**4*tau**4*w + h*r**4*tau**4 + 3*h*r**4*tau*u + 2*h*r**3*tau**5*u**2*w + h*r**3*tau**5*u**2 + h*r**3*tau**5 + h*r**3*tau**2*u**2 + h*r**3*tau**2*w - 3*h*r**2*tau**3*u - h*r**2 - h*r*tau**4*u**2 - h*r*tau**4*w - h*r*tau*u + h*r*tau + h*tau**2*u - r**6*tau**3*u**3 - 2*r**6*tau**3*u**2 + r**6*tau**3*u*w + r**6*tau**3 + 2*r**5*tau**4*u**3*w - 2*r**5*tau**4*u**3 - 2*r**5*tau**4*u**2 - r**5*tau**4*u*w + 5*r**5*tau**4*u + r**5*tau**4 + 2*r**4*tau**5*u**3*w - r**4*tau**5*u**3 + r**4*tau**5*u**2*w**2 - 3*r**4*tau**5*u**2*w + r**4*tau**5*u**2 - 2*r**4*tau**5*u*w + 3*r**4*tau**5*u - r**4*tau**5*w + r**4*tau**2*u**2 + r**4*tau**2 + r**3*tau**6*u**2*w**2 - r**3*tau**6*u**2*w - 2*r**3*tau**6*w - r**3*tau**3*u*w - 2*r**3*tau**3 - 3*r**2*tau**4*u + 2*r*tau**5*u**2*w + 2*r*tau**5*w**2) - d*e*r**2*tau*(h*r**3*tau*u**2 + 2*h*r**3*tau*u - h*r**3*tau*w - 2*h*r**2*tau**2*u**2*w + h*r**2*tau**2*u**2 - 2*h*r**2*tau**2*u + h*r**2*tau**2*w + 2*h*r*tau**3*u**2*w - 2*h*r*tau**3*u**2 - h*r*u + h*tau*u + r**3*tau**2 - 2*r**2*tau**3*u*w + 2*r**2*tau**3*u + r*tau**4*u**2*w**2 - 2*r*tau**4*u**2*w - r*tau + tau**2*u*w) + e**2*r*tau*(5*h*r**5*tau*u - 4*h*r**4*tau**2*u**2*w + h*r**4*tau**2*u**2 + 2*h*r**4*tau**2*u*w - 2*h*r**4*tau**2*u - h*r**4*tau**2*w**2 - h*r**4*tau**2*w - 2*h*r**3*tau**3*u**2*w**2 + 3*h*r**3*tau**3*u**2*w - h*r**3*tau**3*u**2 - 2*h*r**3*tau**3*u*w - 3*h*r**3*tau**3*u + h*r**3*tau**3*w**2 - h*r**3*tau**3*w - 3*h*r**3 + 2*h*r**2*tau**4*u**2*w**2 + h*r**2*tau**4*u**2*w + 2*h*r**2*tau**4*w + 2*h*r**2*tau*u*w - 3*h*r**2*tau*u + 3*h*r**2*tau + 2*h*r*tau**2*u**2*w - 2*h*r*tau**2*u*w + 3*h*r*tau**2*u + 2*h*r*tau**2*w**2 - 2*h*tau**3*u**2*w - 2*h*tau**3*w**2 + r**5*tau**2*u**2 + 2*r**5*tau**2*u - r**5*tau**2*w - r**4*tau**3*u**3*w - 4*r**4*tau**3*u**2*w + r**4*tau**3*u**2 + r**4*tau**3*u*w**2 + r**4*tau**3*w + 2*r**3*tau**4*u**3*w**2 - r**3*tau**4*u**3*w - 2*r**3*tau**4*u*w**2 + r**2*tau**5*u**2*w**3 + r**2*tau**2*w - r*tau**3*u*w**2)], [-a*e*tau*(h*r**5*tau*w - h*r**3*tau**3*w + h*r**2*tau - h*r*tau**2 + r**6*tau + 2*r**5*tau**2*u*w + 2*r**5*tau**2 + 2*r**4*tau**3*u**2 + r**4*tau**3*w + r**3*tau**4*u**2*w - r**3*tau**4*w**2 + 3*r**3*tau*u - r**3*tau*w - r**2*tau**2*u*w - r*tau**3*w - r - tau*u) + b**2*r**2*tau**4*u - b*d*r**2*tau**4*(u**2 - w) + d**2*r**2*tau**3*(r - tau*u*w) + e**2*r*(3*h*r**5*tau*u - 2*h*r**4*tau**2*u**2*w + 2*h*r**4*tau**2*u*w - 2*h*r**4*tau**2*u - h*r**4*tau**2*w**2 - 2*h*r**3*tau**3*u**2*w**2 + 3*h*r**3*tau**3*u**2*w - h*r**3*tau**3*u**2 - 2*h*r**3*tau**3*u*w - h*r**3*tau**3*u + h*r**3*tau**3*w**2 - h*r**3*tau**3*w - h*r**3 + 2*h*r**2*tau**4*u**2*w**2 - h*r**2*tau**4*u**2*w + h*r**2*tau**4*u**2 + h*r**2*tau**4*w - h*r**2*tau*u + h*r**2*tau + h*r*tau**2*u**2*w + h*r*tau**2*u + h*r*tau**2*w**2 - h*tau**3*u**2*w - h*tau**3*w**2 + r**5*tau**2*u**2 + 2*r**5*tau**2*u - r**5*tau**2*w - r**4*tau**3*u**3*w - 4*r**4*tau**3*u**2*w + r**4*tau**3*u**2 + r**4*tau**3*u*w**2 + r**4*tau**3*w - r**4*tau**3 + 2*r**3*tau**4*u**3*w**2 - r**3*tau**4*u**3*w - 2*r**3*tau**4*u*w**2 + 2*r**3*tau**4*u*w - r**3*tau**4*u - r**3*tau*u + r**2*tau**5*u**2*w**3 - r**2*tau**5*u**2*w**2 + r**2*tau**5*u**2*w + r**2*tau**2*u**2*w + r**2*tau**2*w - r*tau**3*u*w**2)]])
    if kind=='cusp' and branch==1:
        return s.Matrix([[-2*a*e*tau**9 - b*e*tau**7*(2*tau - 1)*(h*tau - h + 2*tau**2) - 2*c**2*tau**9 + 2*d**2*tau**11], [-2*a*c*tau**10 - a*e*tau**6*(4*h*tau**3 - 8*h*tau**2 + 3*h*tau + h + 4*tau**3 + 2*tau**2) + 2*b*e*tau**10 - 4*c*d*tau**11 - 2*c*e*tau**8*(2*h*tau - 2*h + 4*tau**2 - 4*tau + 1) + 2*d*e*h*tau**8*(tau - 1) + e**2*tau**3*(4*h**2*tau**4 - 10*h**2*tau**3 + 9*h**2*tau**2 - 4*h**2*tau + h**2 + 8*h*tau**5 - 8*h*tau**4 - 4*h*tau**3 + 4*h*tau**2 + 8*tau**5 - 12*tau**4 + 6*tau**3)], [2*a*c*tau**7*(4*h*tau**3 - 10*h*tau**2 + 8*h*tau - 2*h - 2*tau**3 + 4*tau**2 - tau) - 4*a*d*tau**8*(h*tau**2 - 2*h*tau + h + tau**2) - a*e*tau**4*(8*h**2*tau**4 - 28*h**2*tau**3 + 36*h**2*tau**2 - 20*h**2*tau + 4*h**2 - 2*h*tau**4 + 5*h*tau**3 - 5*h*tau**2 + 2*h*tau + 2*tau**4) - 2*c**2*tau**7*(2*h*tau**2 - 3*h*tau + h + 4*tau**3 - 4*tau**2 + 2*tau) + 2*c*e*tau**4*(h*tau - h - tau)*(2*h*tau**2 - 3*h*tau + h + 4*tau**3 - 6*tau**2 + 3*tau) - 2*d**2*h*tau**9*(tau - 1) - d*e*tau**4*(2*h**2*tau**3 - 5*h**2*tau**2 + 4*h**2*tau - h**2 - 8*h*tau**4 + 12*h*tau**3 - 4*h*tau**2 - 8*tau**5 + 12*tau**4 - 6*tau**3) - e**2*(h*tau - h - tau)*(2*h**2*tau**3 - 5*h**2*tau**2 + 4*h**2*tau - h**2 - 8*h*tau**4 + 14*h*tau**3 - 6*h*tau**2 - 8*tau**5 + 12*tau**4 - 6*tau**3)], [2*a*b*tau**8*(2*h*tau**2 - 4*h*tau + 2*h + tau) + 2*b*d*tau**9*(h + 2*tau)*(tau - 1) + d*e*tau**3*(2*h**2*tau**3 - 5*h**2*tau**2 + 4*h**2*tau - h**2 - 8*h*tau**4 + 14*h*tau**3 - 6*h*tau**2 - 8*tau**5 + 12*tau**4 - 6*tau**3)]])
    if kind=='cusp' and branch==2:
        return s.Matrix([[-a*e*tau**4 - c**2*tau**4 - c*e*tau**2*(tau**2*u - tau**2 - 4*tau*u - tau - 2) + d**2*tau**6], [-a*c*tau**5 + a*e*tau**4*(tau*u - tau + 2*u + 1) + b*e*tau**5 + c*e*tau**4*(u - 1)*(3*tau*u + tau + 2) - d*e*tau**4*(tau*u + tau + 1) - e**2*tau*(3*tau**4*u**3 - 5*tau**4*u**2 + tau**4*u + tau**4 - 2*tau**3*u**3 + 3*tau**3*u**2 - tau**3 - tau**2*u**2 - 3*tau**2 + 4*tau*u - 2*tau + 2)], [a*c*tau**3*(6*tau**2*u - 8*tau**2 - 4*tau*u + 6*tau - 3) - a*e*tau*(6*tau**4*u**2 - 14*tau**4*u + 8*tau**4 - 4*tau**3*u**2 + 11*tau**3*u - 11*tau**3 - 5*tau**2*u + 12*tau**2 + 4*tau*u + tau + 2) + 2*b*d*tau**6 + c**2*tau**3*(tau**2*u - tau**2 - tau*u - 2*tau - 1) + c*e*tau*(6*tau**4*u**3 - 15*tau**4*u**2 + 12*tau**4*u - 3*tau**4 - 4*tau**3*u**3 + 19*tau**3*u**2 - 18*tau**3*u + 3*tau**3 - 11*tau**2*u**2 + 22*tau**2*u - 6*tau**2 - 8*tau*u + 5*tau - 2) - d**2*tau**5*(tau*u + tau + 1) + d*e*tau**2*(6*tau**3*u**2 - 8*tau**3*u + 2*tau**3 - 3*tau**2*u**2 + 6*tau**2*u + tau**2 - 6*tau*u + 4*tau - 2) - e**2*(u - 1)*(tau**2*u - tau**2 + tau - 1)*(6*tau**3*u**2 - 8*tau**3*u + 2*tau**3 - 4*tau**2*u**2 + 10*tau**2*u - 2*tau**2 - 7*tau*u + 5*tau - 2)], [-a*b*tau**4*(2*tau - 1) + a*d*tau**3*(8*tau**2*u - 4*tau**2 - 5*tau*u + 3*tau - 3) - a*e*tau**2*(tau**2*u - tau**2 - 4*tau*u - tau - 2) - d**2*tau**5*(tau*u - tau - 1) + d*e*tau**2*(u - 1)*(6*tau**3*u**2 - 8*tau**3*u + 2*tau**3 - 4*tau**2*u**2 + 10*tau**2*u - 2*tau**2 - 7*tau*u + 5*tau - 2)]])
    raise ValueError((kind,branch))

def unit_on_chart(expression,kind):
    """Every nonconstant factor is an explicitly inverted base parameter."""
    allowed=(r,tau,r-tau) if kind=='node' else (tau,tau-1)
    num,den=s.fraction(s.factor(expression))
    for part in (num,den):
        if part==0:return False
        for factor,_ in s.factor_list(part)[1]:
            if not any(s.simplify(factor/f).is_number for f in allowed):return False
    return True


def original_identities(data,relations,degree):
    """Check sum_i P_i(inputs)*kappa_i=0 over the original coefficient ring.

    Input denominators are cleared only by units, before polynomial products.
    Thus this identity check survives every parameter specialization in scope.
    """
    source=data['source_variables'];params=data['parameters'];coords=data['variables']
    ground=s.QQ.poly_ring(*params) if params else s.QQ
    input_polys=[s.Poly(g,*source) for g in data['inputs']]
    denominator=s.lcm([s.denom(x) for g in input_polys for x in g.coeffs()])
    assert unit_on_chart(denominator,data['kind'])
    inputs=[s.Poly(s.expand(g*denominator),*source,domain=ground) for g in data['inputs']]
    kernel=[s.Poly(k,*source,domain=ground) for k in data['old_kernel']]
    zero=s.Poly(0,*source,domain=ground)
    for col in range(relations.cols):
        total=zero
        for i in range(4):
            p=s.Poly(relations[i,col],*coords,domain=ground)
            for mon,coeff in p.terms():
                if coeff==0:continue
                assert sum(mon)==degree
                term=kernel[i].mul_ground(coeff)
                for power,section in zip(mon,inputs):
                    if power:term=term*section**power
                total=total+term
        assert total.is_zero,(data['kind'],data.get('branch'),col)
    return str(s.factor(denominator))


def _eq(left,right=0):
    assert s.cancel(left-right)==0,(left,right)


def verify(kind):
    data=model(kind);L=linear_relations(kind)
    denominator=original_identities(data,L,1)
    frame=s.Matrix(20,4,lambda i,j:s.expand(L[i//5,j]).coeff(VARIABLES[i%5]))
    indices=[1,7,16,17] if kind=='node' else [2,11,16,17]
    frame_minor=s.factor(frame.extract(indices,range(4)).det())
    assert unit_on_chart(frame_minor,kind)
    # Hence the ORIGINAL 22-by-20 degree-one operator has rank <=16 everywhere.
    # Its full kernel is not required to be exactly four dimensional here.
    min_e=L.extract([0,1],[2,3]).det()
    min_c=L.subs(e,0).extract([1,3],[1,3]).det()
    _eq(min_e,r**2*tau**2*e**2 if kind=='node' else -tau**5*e**2)
    _eq(min_c,tau**2*c**2 if kind=='node' else tau**8*c**2)
    reduced=L.subs({c:0,e:0})
    if kind=='node':
        _eq(reduced[2,2],r**2*tau**2*d)
        _eq(reduced[3,2],r*tau**2*(b-u*d))
        _eq(reduced[0,0],r*tau*(tau*b+(r-tau*u)*d))
        _eq(reduced[1,0],r**2*tau*a)
        B=u-r/tau
    else:
        _eq(reduced[2,2],-tau**4*d)
        _eq(reduced[3,2],tau**4*(b-(u-1)*d))
        _eq(reduced[0,0],tau**7*(b-(u-1+1/tau)*d))
        _eq(reduced[1,0],tau**6*a)
        B=u-1+1/tau
    # If (b,d)!=(0,0), col2!=0 and rank<=1 forces a=0,b=B*d,d!=0.
    Q={a:0,b:B,c:0,d:1,e:0};Lq=L.subs(Q)
    pa={a:1,b:0,c:0,d:0,e:0}
    direction=s.Matrix([0,r**2,r**4-2*r,1-2*r**3]) if kind=='node' else s.Matrix([0,1,-3,2])
    pa_factor=tau if kind=='node' else tau**6
    assert (L.subs(pa)[:,0]-pa_factor*direction).applyfunc(s.cancel).is_zero_matrix
    assert L.subs(pa)[:,1:].is_zero_matrix
    witnesses=[]
    if kind=='node':
        witness=quadratic_witness(kind)
        den=original_identities(data,witness,2)
        _eq(witness[0].subs(Q),-r**3*tau**3)
        minor=s.factor(s.Matrix.hstack(L[:,2],witness).subs(Q).extract([0,2],[0,1]).det())
        _eq(minor,r**5*tau**5)
        witnesses.append({'branch':'all parameters','denominator':den,'nonzero_minor':str(minor)})
    else:
        theta=1-1/tau
        E=h*(tau-1)-tau**3*(u**2+v-theta**2)
        delta12=Lq.extract([2,3],[1,2]).det()
        delta02=Lq.extract([2,3],[0,2]).det()
        _eq(delta12,tau**7*E)
        _eq(delta02-tau*B*delta12,2*tau**11*B*(u*B+v))
        branches={1:{u:theta,v:h*(tau-1)/tau**3},2:{v:-u*B,h:tau**2*B}}
        for branch,sub in branches.items():
            special=model(kind,branch);witness=quadratic_witness(kind,branch)
            den=original_identities(special,witness,2)
            Qb={a:0,b:0 if branch==1 else B,c:0,d:1,e:0}
            Lb=L.subs(sub,simultaneous=True)
            _eq(witness[0].subs(Qb),2*tau**11 if branch==1 else tau**6)
            minor=s.factor(s.Matrix.hstack(Lb[:,2],witness).subs(Qb).extract([0,2],[0,1]).det())
            _eq(minor,2*tau**15 if branch==1 else tau**10)
            witnesses.append({'branch':branch,'denominator':den,'nonzero_minor':str(minor)})
    # This single coefficient proves that det L is never the zero polynomial.
    coeff_ring=s.QQ.poly_ring(*(data['parameters']+VARIABLES))
    det_restricted=L.subs({c:0,d:0}).to_DM().convert_to(coeff_ring).det().as_expr()
    coefficient=s.Poly(det_restricted,*VARIABLES).coeff_monomial(a*b**2*e)
    _eq(coefficient,r**4*tau**5 if kind=='node' else tau**18)
    return {'kind':kind,'scope':'one finite root h and one infinity; h arbitrary',
            'input_denominator':denominator,'linear_frame_minor':str(frame_minor),
            'original_degree_one_operator_rank_upper_bound':16,
            'complete_linear_kernel_required':False,
            'quadratic_witnesses':witnesses,'determinant_coefficient_a_b2_e':str(coefficient),
            'three_generator_locus':'{[1:0:0:0:0]}',
            'exact_mu_at_Pa':3,'exact_mu_uses':'all-degree evaluation-line lemma',
            'double_infinity_included':False}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json",type=Path)
    args=parser.parse_args()
    results=[]
    for kind in ['node','cusp']:
        results.append(verify(kind))
        print(kind,'original coefficient identities and D3 certificate: PASS',flush=True)
    output={'date':'2026-12-03','version':1,'results':results,
            'verification':'exact polynomial identities over Q; no numerical specialization'}
    if args.json:
        args.json.write_text(json.dumps(output,ensure_ascii=False,indent=2)+'\n')


if __name__=='__main__':main()
