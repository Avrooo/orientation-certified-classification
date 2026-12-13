import time,csv,sys
from events import *
from local_updates_v1 import build

def quotient_extended(F,n):
 ds=[(n+1)//2,n//2+1]; nf={};bas=[]
 for k in range(max(n,2*n-2)+1):
  mm=mons(k);L=[S.Poly(p*m,u,w) for p,j in zip(F,ds) if k>=j for m in mons(k-j)]
  H=S.Matrix([[p.coeff_monomial(m) for m in mm] for p in L]) if L else S.zeros(0,k+1)
  assert not H.has(d)
  if L:
   _,rows=H.T.rref(); L=[L[i] for i in rows];H=H[list(rows),:]
  _,piv=H.rref();assert len(piv)==len(L)
  for i,m in enumerate(mm):
   if i not in piv:bas.append(m);nf[m]=m
  if L:
   T=H[:,list(piv)].inv();res=[]
   for p in L:res.append(sum(c*nf.get(u**i*w**j,0) for (i,j),c in p.terms()))
   nf.update({mm[i]:S.expand(-sum(c*z for c,z in zip(T[row,:],res))) for row,i in enumerate(piv)})
 assert len(bas)==ds[0]*ds[1]
 def matrix(v):
  P=[S.Poly(S.expand(sum(c*nf[u**i*w**j] for (i,j),c in S.Poly(v*m,u,w).terms())),u,w) for m in bas]
  return DomainMatrix.from_Matrix(S.Matrix([[p.coeff_monomial(b) for p in P] for b in bas])).convert_to(K)
 return matrix(u),matrix(w),matrix(S.diff(F[0],u)*S.diff(F[1],w)-S.diff(F[0],w)*S.diff(F[1],u)),bas,nf

def new(n,t):
 start=time.perf_counter();F=constraints(n,t);U,W,J,bas,nf=quotient_extended(F,n);prep=time.perf_counter()-start
 st=time.perf_counter();h=poly(J.det());ax=poly(U.det());ay=poly(W.det());dettime=time.perf_counter()-st
 return F,U,W,J,bas,nf,h,ax,ay,prep,dettime
if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser();p.add_argument('--min',type=int,default=1);p.add_argument('--max',type=int,default=6);p.add_argument('--t',default='1/10');p.add_argument('--out',default='jacobian');a=p.parse_args();t=S.Rational(a.t)
 with open(a.out+'.csv','w') as f:
  wr=csv.writer(f);wr.writerow(['n','t','B','deg','prep_s','det_s','old_s','constant_ratio','intervals'])
  for n in range(a.min,a.max+1):
   print('start',n,flush=True);F,U,W,J,bas,nf,h,ax,ay,prep,dt=new(n,t); print('new',prep,dt,flush=True)
   st=time.perf_counter();_,A,(old,ox,oy),E,OU,OW=build(n,t);oldtime=time.perf_counter()-st
   assert U==OU and W==OW and ax==ox and ay==oy
   rat=h.exquo(old);assert rat.degree()==0 and rat.LC()!=0; assert norm(h*ax*ay*S.Poly(d,d))==E
   row=[n,t,len(bas),h.degree(),prep,dt,oldtime,str(rat.LC()),len(boxes(E))+1];wr.writerow(row);f.flush();print(row,flush=True)
