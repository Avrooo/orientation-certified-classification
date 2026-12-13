"""J12 anchored scalar cofactor polynomial certificates. No interval linear solve.
The degree bounds use filtered complete-intersection basis and coordinate multipliers.
"""
from verified_kernel import *
from functools import lru_cache
import verified_kernel as vk

def freeze(C):return tuple(tuple(tuple(c) for c in row) for row in C)

def toK(C):
 return [[K.from_sympy(S.Poly.from_list(c,d).as_expr()) for c in row] for row in C]

@lru_cache(None)
def scalars(C,coords):
 A=toK(C);B=len(A);n=next(i for i in range(1,2*B+1) if (i+1)**2//4==B);rho=n-1
 # In the regular-event implementation, H uses two coordinate multipliers;
 # H_U and H_w each use one other multiplier.
 gdeg=0 if len(coords)==2 else 1
 cap=(B-2)*rho+(B-1)*gdeg
 if B==1:co=S.Poly(1,d,domain=QQ)
 else:co=determinant_interp(DomainMatrix.from_list([row[:-1] for row in A[:-1]],K),cap)
 out=[co]
 for M in coords:
  M=toK(M);rows=A[:-1]+[M[-1]]
  out.append(determinant_interp(DomainMatrix.from_list(rows,K),cap+1))
 assert not co.is_zero
 return tuple(out)

@lru_cache(None)
def reduced(C,coords,event):
 return tuple(tuple(primitive(p.rem(event)).all_coeffs()) for p in scalars(C,coords))

def certify(C,coords,event,ab,tiers=(96,160,256,384,512,768,1024,1536)):
 P=reduced(freeze(C),tuple(freeze(M) for M in coords),event)
 a,b=ab
 for tries,bits in enumerate(tiers,1):
  if a!=b:a,b=event.refine_root(a,b,eps=S.Rational(1,2**(bits//2)))
  D=Dyadic(bits);z=(D.rat(a)[0],D.rat(b)[1]);s=[D.sign(D.eval(c,z)) for c in P]
  if all(s):return s[0],[s[0]*j for j in s[1:]],bits,tries
 raise ValueError('scalar sign budget exhausted')

if __name__=='__main__':
 import runpy
 # execute original CLI with patched certifier by copying the entry point.
 vk.certify=certify
 import sys
 s=open('verified_kernel.py').read().split("if __name__=='__main__':",1)[1]
 import textwrap
 run=vk.run
 exec(textwrap.dedent(s))
