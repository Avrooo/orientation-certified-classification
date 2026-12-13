from residue_trace import *
from sympy.polys.rings import ring

def fast_constraints(n,t):
 R,u0,w0,d0=ring('u,w,d',QQ);t=QQ.convert(t);q=1+4*t*t;r=1-2*t;m=1+2*t;O=r*m/q;g=2*t/q;k=q/r;h=m/r
 A=[R.zero]*4+[R.one];B=[R.zero]*2+[R.one]
 for i in range(1,n+3):
  j=n+2-i;M=n+3-i;N=(n+4-i)*M;W=w0 if i%2==0 else R.one;C=j*(1+4*t*g)-(n+2)*O+4*t*g
  b=(-u0*A[-2]/4-t*h*M*W*B[-1]-g*t*d0*N*B[-2])/(i*O)
  a=b-k*W*A[-1]/2-(d0*C+2*t*q*w0/r**2-2)*A[-2]/4-t*d0*h*M*W*A[-3]/4-g*t*d0*d0*N*A[-4]/4;A.append(a);B.append(b)
 return A[-2:]

def graded_quotient(fs,n):
 ds=[(n+1)//2,n//2+1]; B=ds[0]*ds[1]; nf={};basis=[]; coeffs=[]
 for f in fs:
  terms={}
  for (i,j,k),a in f.items():
   if (i,j) not in terms:terms[i,j]=K.zero
   terms[i,j][(k,)]=a
  coeffs.append(terms)
 for k in range(n+1):
  mm=[(i,k-i) for i in range(k+1)];L=[]
  for f,deg in zip(coeffs,ds):
   if k>=deg:
    for i in range(k-deg+1):
     j=k-deg-i; L.append({(a+i,b+j):c for (a,b),c in f.items()})
  H=S.Matrix([[S.Rational(p.get(m,K.zero).get((0,),QQ.zero)) for m in mm] for p in L]) if L else S.zeros(0,k+1)
  _,piv=H.rref();assert len(piv)==len(L)
  for i,m in enumerate(mm):
   if i not in piv:
    nf[m]={len(basis):K.one};basis.append(m)
  if L:
   T=H[:,list(piv)].inv();res=[]
   for p in L:
    row={}
    for m,c in p.items():
     if m not in nf:continue
     for j,b in nf[m].items():row[j]=row.get(j,K.zero)+c*b
    res.append(row)
   for l,i in enumerate(piv):
    row={}
    for c,z in zip(T[l,:],res):
     if c:
      cc=QQ.convert(-c)
      for j,b in z.items():row[j]=row.get(j,K.zero)+cc*b
    nf[mm[i]]={j:b for j,b in row.items() if b}
 assert len(basis)==B
 def matrix(a,b):
  P=[nf[i+a,j+b] for i,j in basis];return DomainMatrix.from_list([[p.get(j,K.zero) for p in P] for j in range(B)],K)
 return matrix(1,0),matrix(0,1),[u**i*w**j for i,j in basis]

def fast_build2(n,t):
 st=time.perf_counter();fs=fast_constraints(n,t);F=[p.as_expr() for p in fs];U,W,bas=graded_quotient(fs,n);tq=time.perf_counter()-st
 st=time.perf_counter();H,tr=trace_fast(F,U,W,bas,n);A=[H,H*U,H*W,H*U*W];th=time.perf_counter()-st
 st=time.perf_counter();B=len(bas);h,ax,ay=[determinant_interp(M,D) for M,D in zip([H,U,W],[(n-1)*B,B,B])];E=norm(h*ax*ay*S.Poly(d,d));td=time.perf_counter()-st
 return (F,A,[h,ax,ay],E,U,W),(tq,th,td)

if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser();p.add_argument('--min',type=int,default=1);p.add_argument('--max',type=int,default=7);p.add_argument('--t',default='1/10');p.add_argument('--out',default='graded');p.add_argument('--baseline-max',type=int,default=5);a=p.parse_args();t=S.Rational(a.t)
 with open(a.out+'.csv','w') as f:
  wr=csv.writer(f);wr.writerow(['n','t','B','degree','quotient_s','trace_s','det_s','total_s','old_s','match','events'])
  for n in range(a.min,a.max+1):
   print('start',n,flush=True);new,ts=fast_build2(n,t);F,A,P,E,U,W=new;oldtime='';match='not run'
   if n<=a.baseline_max:
    st=time.perf_counter();old=build(n,t);oldtime=time.perf_counter()-st;assert all(S.expand(f-g)==0 for f,g in zip(F,old[0])) and new[1:4]==old[1:4] and U.to_list()==old[4].to_list() and W.to_list()==old[5].to_list();match='exact'
   row=[n,t,U.shape[0],P[0].degree(),*ts,sum(ts),oldtime,match,len(boxes(E))];wr.writerow(row);f.flush();print(row,flush=True)
