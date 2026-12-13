"""Deterministic CRT reconstruction with an a priori integer coefficient bound."""
from graded import *
from math import prod

def detmod(A,p):
 A=[r[:] for r in A];det=1;n=len(A)
 for k in range(n):
  j=next((i for i in range(k,n) if A[i][k]%p),None)
  if j is None:return 0
  if j!=k:A[j],A[k]=A[k],A[j];det=-det
  a=A[k][k]%p;det=det*a%p;inv=pow(a,-1,p)
  for i in range(k+1,n):
   v=A[i][k]*inv%p
   for l in range(k+1,n):A[i][l]=(A[i][l]-v*A[k][l])%p
 return det%p

def interpmod(v,p):
 out=[0]*len(v);fall=[1];fac=1
 for k in range(len(v)):
  c=v[0]*pow(fac,-1,p)%p
  for j,a in enumerate(fall):out[j]=(out[j]+c*a)%p
  v=[(b-a)%p for a,b in zip(v,v[1:])];fall=[-k*fall[0]%p]+[(fall[j-1]-k*fall[j])%p for j in range(1,len(fall))]+[fall[-1]];fac=fac*(k+1)%p
 return out

def crt_det(M,D):
 a,scale=int_rows(M);bound=prod(sum(abs(c) for f in row for c in f) for row in a)
 if bound==0:return S.Poly(0,d,domain=QQ),0,0
 mod=1;res=[0]*(D+1);p=2**61;count=0
 while mod<=2*bound:
  p=int(S.prevprime(p));assert p>D
  aa=[[tuple(c%p for c in f) for f in row] for row in a]
  vals=[detmod([[horner(f,z)%p for f in row] for row in aa],p) for z in range(D+1)];coef=interpmod(vals,p);inv=pow(mod,-1,p)
  res=[x+mod*((y-x)*inv%p) for x,y in zip(res,coef)];mod*=p;count+=1
 out=[x if x<=mod//2 else x-mod for x in res];assert all(abs(x)<=bound for x in out)
 return S.Poly.from_list([QQ(c,scale) for c in reversed(out)],d,domain=QQ),count,bound.bit_length()
if __name__=='__main__':
 with open('modular_audit.csv','w') as f:
  wr=csv.writer(f);wr.writerow(['n','t','matrix','degree_bound','primes','bound_bits','crt_s','integer_interp_s','match'])
  for t in [S.Rational(1,10),S.Rational(1,4)]:
   for n in range(1,5):
    fs=fast_constraints(n,t);U,W,bas=graded_quotient(fs,n);H,_=trace_fast([p.as_expr() for p in fs],U,W,bas,n);B=len(bas)
    for label,M,D in [('trace',H,(n-1)*B),('U-axis',U,B),('w-axis',W,B)]:
     st=time.perf_counter();q,np,bits=crt_det(M,D);a=time.perf_counter()-st;st=time.perf_counter();v=determinant_interp(M,D);b=time.perf_counter()-st;assert q==v;wr.writerow([n,t,label,D,np,bits,a,b,1]);f.flush()
    print('pass',n,t,flush=True)
