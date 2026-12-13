from physical import *
from local_updates_v1 import count_from
from local_updates_v1 import count_from
from fallback import strict_mats,strict_count,factor_at
from interval_local import Dyadic,interval_cofactors
from math import lcm
import numpy as np

def coeff(M):return [[S.Poly(K.to_sympy(p),d).all_coeffs() for p in row] for row in M.to_list()]
def solve_block(D,A,k):
 m=len(A);ids=[i for i in range(m) if i!=k];N=len(ids);a=[[A[i][j] for j in ids]+[D.sub((0,0),A[i][k])] for i in ids];s=1
 for j in range(N):
  i=max(range(j,N),key=lambda i:min(abs(a[i][j][0]),abs(a[i][j][1])) if D.sign(a[i][j]) else -1);p=D.sign(a[i][j])
  if not p:raise ZeroDivisionError
  if i!=j:a[i],a[j]=a[j],a[i];s=-s
  s*=p
  for i in range(j+1,N):
   v=D.div(a[i][j],a[j][j])
   for l in range(j+1,N+1):a[i][l]=D.sub(a[i][l],D.mul(v,a[j][l]))
 v=[(0,0)]*m;v[k]=(D.S,D.S)
 for j in range(N-1,-1,-1):
  z=a[j][-1]
  for l in range(j+1,N):z=D.sub(z,D.mul(a[j][l],v[ids[l]]))
  v[ids[j]]=D.div(z,a[j][j])
 return s,v

def certify(C,coords,event,ab,tiers=(96,160,256,384)):
 a,b=ab;m=len(C);tries=0
 for bits in tiers:
  if a!=b:a,b=event.refine_root(a,b,eps=S.Rational(1,2**(bits//2)))
  D=Dyadic(bits);z=(D.rat(a)[0],D.rat(b)[1]);A=[[D.eval(c,z) for c in row] for row in C]
  try:
   mid=np.array([[(q[0]+q[1])/(2*D.S) for q in row] for row in A]);ev,V=np.linalg.eigh(mid);order=np.argsort(-np.abs(V[:,np.argmin(np.abs(ev))])).tolist()
  except (ValueError,OverflowError,np.linalg.LinAlgError):order=list(range(m))
  for k in order:
   tries+=1
   try:s,v=solve_block(D,A,k)
   except ZeroDivisionError:continue
   signs=[]
   for M in coords:
    v0=(0,0)
    for c,q in zip(M[k],v):v0=D.add(v0,D.mul(D.eval(c,z),q))
    signs.append(D.sign(v0))
   if all(signs):return s,signs,bits,tries
 raise ValueError('budget exhausted')

def qeval(p,z):
 v=QQ.zero
 if p:
  for i in range(int(p.degree()),-1,-1):v=v*z+p.get((i,),QQ.zero)
 return v

def int_inertia(M,z):
 z=QQ.convert(z);Q=[[qeval(p,z) for p in row] for row in M.to_list()];den=lcm(*(int(q.denominator) for row in Q for q in row));A=[[int(q*den) for q in row] for row in Q];sig=0;prev=1
 while A:
  m=len(A);i=next((i for i in range(m) if A[i][i]),None)
  if i is None:
   ij=next(((i,j) for i in range(m) for j in range(i+1,m) if A[i][j]),None)
   if ij is None:break
   i,j=ij
   for k in range(m):A[i][k]+=A[j][k]
   for k in range(m):A[k][i]+=A[k][j]
  ids=[k for k in range(m) if k!=i];p=A[i][i];sig+=1 if p*prev>0 else -1;T=[]
  for k in ids:
   row=[]
   for l in ids:
    a,r=divmod(p*A[k][l]-A[k][i]*A[i][l],prev);assert r==0;row.append(a)
   T.append(row)
  A=T;prev=p
 return sig

def horner_inertia(M,z):
 z=QQ.convert(z);a=[[qeval(p,z) for p in row] for row in M.to_list()];sig=0
 while a:
  m=len(a);k=next((i for i in range(m) if a[i][i]),None)
  if k is None:
   ij=next(((i,j) for i in range(m) for j in range(i+1,m) if a[i][j]),None)
   if ij is None:break
   i,j=ij;v=a[i][j];keep=[i0 for i0 in range(m) if i0 not in ij];a=[[a[p][q]-(a[p][i]*a[j][q]+a[p][j]*a[i][q])/v for q in keep] for p in keep];continue
  v=a[k][k];sig+=sg(v);keep=[i for i in range(m) if i!=k];col=[a[p][k]/v for p in keep];a=[[a[p][q]-col[i]*a[k][q] for q in keep] for i,p in enumerate(keep)]
 return sig

def jump(s,signs,j):
 if j==0:
  a,b=signs;return [s,s*a,s*b,s*a*b]
 if j==1:return [0,s,0,s*signs[0]]
 return [0,0,s,s*signs[0]]

def event_type(P,ab,regular):
 l,r=ab
 if regular:hit=[j for j,p in enumerate(P) if (p.eval(l)==0 if l==r else sg(p.eval(l))*sg(p.eval(r))<0)]
 else:hit=[j for j,p in enumerate(P) if p.degree()>0 and (p.eval(l)==0 if l==r else p.count_roots(l,r)>0)]
 if len(hit)!=1:return None
 j=hit[0];g=P[j].gcd(P[j].diff())
 if not regular and g.degree()>0 and (g.eval(l)==0 if l==r else g.count_roots(l,r)>0):return None
 return j

def run(n,t,chart,writer,tiers=(96,160,256,384),audit=True,adaptive=False):
 st=time.perf_counter();(F,A,P,E,U,W),ts=(physical_build(n,t) if chart=='physical' else fast_build2(n,t));bt=time.perf_counter()-st
 st=time.perf_counter();ib=boxes(E);sp=samples(ib) if ib else [S.Integer(0)];it=time.perf_counter()-st
 P=list(map(primitive,P));h,ax,ay=P;D=list(map(primitive,[h,h*ax,h*ay,h*ax*ay]));regular=all(p.gcd(p.diff()).degree()==0 for p in P) and all(p.gcd(q).degree()==0 for p,q in [(h,ax),(h,ay),(ax,ay)])
 cf=lambda s,z:physical_count_from(s) if chart=='physical' else count_from(s,z)
 st=time.perf_counter();C=list(map(coeff,A[:3]));CU,CW=coeff(U),coeff(W);s=[horner_inertia(M,sp[0]) for M in A];pred=[s.copy()];out=[];ks=tries=fb=maxbits=jumps=reg=0;full=4;fallback_mats=None
 for i,(ab,m) in enumerate(ib):
  old=s.copy();z=sp[i+1];l,r=ab;bits=attempt=0;mode='kernel';signs=[]
  if chart=='scaled' and l==r==0:
   assert all(p.eval(0)!=0 for p in P);pred.append(s.copy());out.append((ab,'scale',None,old,s.copy(),'scale',0,0,[]));continue
  j=event_type(P,ab,regular);typ=['fold','U-axis','w-axis'][j] if j is not None else 'nonregular'
  if j is not None:
   reg+=1
   try:
    if adaptive and n<=4:raise ValueError('small degree sampling policy')
    co,signs,bits,attempt=certify(C[j],[CU,CW] if j==0 else [CW] if j==1 else [CU],P[j],ab,tiers);ks+=1;tries+=attempt;maxbits=max(maxbits,bits);dj=jump(2*sg(D[j].eval(z))*co,signs,j);s=[a+b for a,b in zip(s,dj)];jumps+=sum(x!=0 for x in dj)
   except ValueError:mode='sample_fallback';fb+=1;s=[horner_inertia(M,z) for M in A];full+=4
   before=cf(old,sp[i]);after=cf(s,z)
   if j==0:
    assert abs(after[0]-before[0])==2 and abs(after[1]-before[1]) in (0,2);bound=((before[0]+after[0])//2,(before[1]+after[1])//2)
   else:
    assert before[0]==after[0] and abs(before[1]-after[1])<=1;bound=(before[0],min(before[1],after[1]))
  else:
   mode='algebraic_fallback';fb+=1;s=[horner_inertia(M,z) for M in A];full+=4
   if fallback_mats is None:fallback_mats=strict_mats(A[0],U,W)
   bound=strict_count(fallback_mats,factor_at(E,ab),ab,1 if chart=='physical' else sg(z))
  pred.append(s.copy());out.append((ab,typ,bound,old,s.copy(),mode,bits,attempt,signs))
 kt=time.perf_counter()-st
 st=time.perf_counter();baseline=[[horner_inertia(M,z) for M in A] for z in sp];ht=time.perf_counter()-st;assert pred==baseline
 st=time.perf_counter();orig=[[inertia(M,z) for M in A] for z in sp];ot=time.perf_counter()-st;assert orig==baseline
 st=time.perf_counter();C4=list(map(coeff,A));ss=baseline[0].copy();num=0
 for i,(ab,typ,bound,left,right,mode,bits,attempt,signs) in enumerate(out):
  if typ=='scale':continue
  if typ=='nonregular':ss=baseline[i+1].copy();continue
  j=['fold','U-axis','w-axis'].index(typ);which=[[0,1,2,3],[1,3],[2,3]][j];co,b=interval_cofactors(C4,which,P[j],ab);num+=len(which)
  for k in which:ss[k]+=2*sg(D[k].eval(sp[i+1]))*co[k]
  assert ss==right
 jt=time.perf_counter()-st;et=0
 if audit:
  st=time.perf_counter();vals=[(physical_count(F,n,z) if chart=='physical' else count(F,n,z)) for z in sp];et=time.perf_counter()-st;assert vals==[cf(a,z) for a,z in zip(pred,sp)]
 for i,(ab,typ,bound,left,right,mode,bits,attempt,signs) in enumerate(out):writer.writerow([n,t,chart,str(ab),typ,str(bound),str(cf(left,sp[i])),str(cf(right,sp[i+1])),str(signs),mode,bits,attempt])
 return [n,t,chart,len(sp),reg,ks,tries,num,fb,full,maxbits,jumps,bt,it,kt,ht,ot,jt,et]

if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser();p.add_argument('--min',type=int,default=1);p.add_argument('--max',type=int,default=6);p.add_argument('--t',default='1/10');p.add_argument('--chart',choices=['physical','scaled'],default='physical');p.add_argument('--out',default='run');p.add_argument('--skip-elim',action='store_true');p.add_argument('--adaptive',action='store_true');a=p.parse_args()
 with open(a.out+'_summary.csv','w') as f,open(a.out+'_events.csv','w') as g:
  wr=csv.writer(f);wr.writerow(['n','t','chart','cells','regular_events','kernel_success','attempts_successful','old_cofactors','fallback','full_signatures','maxbits','signature_jumps','build_s','isolation_s','kernel_s','horner_sample_s','rational_sample_s','old_local_s','elimination_s']);ew=csv.writer(g);ew.writerow(['n','t','chart','event_box','type','boundary','left','right','coordinate_signs','mode','bits','attempts'])
  for n in range(a.min,a.max+1):
   print('start',n,flush=True);r=run(n,S.Rational(a.t),a.chart,ew,audit=not a.skip_elim,adaptive=a.adaptive);wr.writerow(r);f.flush();g.flush();print(r,flush=True)
