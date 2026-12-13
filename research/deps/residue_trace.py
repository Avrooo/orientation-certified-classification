"""Exact residue-functional trace, determinant interpolation, and comparisons."""
from events import *
from local_updates_v1 import build
from math import lcm
from functools import lru_cache

def row_factory(U,W,initial):
 sp=[[[ (j,c) for j,c in enumerate(row) if c] for row in M.to_list()] for M in (U,W)]; B=len(initial)
 @lru_cache(None)
 def row(i,j):
  if i==j==0:return initial
  a=row(i-1,j) if i else row(i,j-1); M=sp[0 if i else 1]; r=[K.zero]*B
  for k,c in enumerate(a):
   if c:
    for v,h in M[k]:r[v]=r[v]+c*h
  return tuple(r)
 return row

def trace_fast(F,U,W,bas,n):
 B=len(bas);ds=[int(S.total_degree(m)) for m in bas];assert ds[-1]==n-1 and ds.count(n-1)==1
 top=tuple(K.one if i==B-1 else K.zero for i in range(B));rho=row_factory(U,W,top)
 J=S.Poly(S.diff(F[0],u)*S.diff(F[1],w)-S.diff(F[0],w)*S.diff(F[1],u),u,w)
 tr=[K.zero]*B
 for (i,j),c in J.terms():
  v=rho(i,j);c=K.from_sympy(c)
  for k,a in enumerate(v):
   if a:tr[k]=tr[k]+c*a
 assert tr[0] and tr[0].degree()==0
 scale=K.convert(B).exquo(tr[0]); tr=tuple(a*scale for a in tr)
 row=row_factory(U,W,tr);H=DomainMatrix.from_list([list(row(int(S.degree(b,u)),int(S.degree(b,w)))) for b in bas],K)
 assert H==H.transpose()
 return H, tr

def int_rows(M):
 a=M.to_list();out=[];scale=1
 for row in a:
  den=lcm(*(int(c.denominator) for p in row for c in p.values()));scale*=den
  out.append([tuple(int(p.get((i,),QQ.zero)*den) for i in range(int(p.degree())+1)) if p else () for p in row])
 return out,scale

def horner(p,x):
 v=0
 for a in reversed(p):v=v*x+a
 return v

def det_int(A):
 A=[r[:] for r in A];n=len(A);sgn=1;prev=1
 if n==0:return 1
 for k in range(n-1):
  if A[k][k]==0:
   r=next((r for r in range(k+1,n) if A[r][k]),None)
   if r is None:return 0
   A[k],A[r]=A[r],A[k];sgn=-sgn
  pivot=A[k][k]
  for i in range(k+1,n):
   for j in range(k+1,n):A[i][j]=(A[i][j]*pivot-A[i][k]*A[k][j])//prev
   A[i][k]=0
  prev=pivot
 return sgn*A[-1][-1]

def interpolate_integer(values):
 out=[0]*len(values);fall=[1];fac=1
 for k in range(len(values)):
  c,r=divmod(values[0],fac);assert r==0
  for j,a in enumerate(fall):out[j]+=c*a
  values=[b-a for a,b in zip(values,values[1:])]
  fall=[-k*fall[0]]+[fall[j-1]-k*fall[j] for j in range(1,len(fall))]+[fall[-1]];fac*=k+1
 return out

def determinant_interp(M,D):
 a,scale=int_rows(M);vals=[det_int([[horner(p,z) for p in row] for row in a]) for z in range(D+1)];p=interpolate_integer(vals)
 return S.Poly.from_list([QQ(c,scale) for c in reversed(p)],d,domain=QQ)

def fast_build(n,t,mode='interp'):
 st=time.perf_counter();F=constraints(n,t);U,W,bas=quotient(F,n);tq=time.perf_counter()-st
 st=time.perf_counter();H,tr=trace_fast(F,U,W,bas,n);A=[H,H*U,H*W,H*U*W];th=time.perf_counter()-st
 st=time.perf_counter();B=len(bas);h,ax,ay=[determinant_interp(M,D) if mode=='interp' else poly(M.det()) for M,D in zip([H,U,W],[(n-1)*B,B,B])];E=norm(h*ax*ay*S.Poly(d,d));td=time.perf_counter()-st
 return (F,A,[h,ax,ay],E,U,W),(tq,th,td)
if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser();p.add_argument('--min',type=int,default=1);p.add_argument('--max',type=int,default=7);p.add_argument('--t',default='1/10');p.add_argument('--out',default='residue');p.add_argument('--baseline-max',type=int,default=5);p.add_argument('--mode',default='interp');a=p.parse_args();t=S.Rational(a.t)
 with open(a.out+'.csv','w') as f:
  wr=csv.writer(f);wr.writerow(['n','t','B','degree','quotient_s','trace_s','det_s','total_s','old_s','match','events'])
  for n in range(a.min,a.max+1):
   print('start',n,flush=True);new,ts=fast_build(n,t,a.mode);F,A,P,E,U,W=new;oldtime='';match='not run'
   if n<=a.baseline_max:
    st=time.perf_counter();old=build(n,t);oldtime=time.perf_counter()-st;assert new==old;match='exact'
   row=[n,t,U.shape[0],P[0].degree(),*ts,sum(ts),oldtime,match,len(boxes(E))];wr.writerow(row);f.flush();print(row,flush=True)
