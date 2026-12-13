"""J12 direct count propagation: p+1 forms, no mixed-weight signatures
on regular events. Rabi p=2 implementation; existing build still makes H_Uw
for reference audits; no claim of savings in that shared build.
"""
from verified_kernel import *
from anchored import certify

def update_counts(R,N,j,cross,signs,physical_sign):
 # cross=sign of the scalar crossing form (+1 or -1).
 if j==0:
  return R+2*cross,N+2*cross*int(all(physical_sign*s>0 for s in signs))
 return R,N+physical_sign*cross*int(all(physical_sign*s>0 for s in signs))

def run_direct(n,t,chart,ew):
 st=time.perf_counter();(F,A,P,E,U,W),ts=(physical_build(n,t) if chart=='physical' else fast_build2(n,t));bt=time.perf_counter()-st
 st=time.perf_counter();ib=boxes(E);sp=samples(ib) if ib else [S.Integer(0)];it=time.perf_counter()-st
 P=list(map(primitive,P));h,ax,ay=P;D=list(map(primitive,[h,h*ax,h*ay]));regular=all(p.gcd(p.diff()).degree()==0 for p in P) and all(p.gcd(q).degree()==0 for p,q in [(h,ax),(h,ay),(ax,ay)])
 exact=lambda z:physical_count(F,n,z) if chart=='physical' else count(F,n,z)
 cf=lambda s,z:physical_count_from(s) if chart=='physical' else count_from(s,z)
 st=time.perf_counter();C=list(map(coeff,A[:3]));CU,CW=coeff(U),coeff(W);r,N=exact(sp[0]);pred=[(r,N)];events=succ=tries=fbs=maxbits=0;initializations=1;strict=None
 for i,(ab,m) in enumerate(ib):
  old=(r,N);z=sp[i+1];l,b=ab;bits=attempt=0;mode='anchored';signs=[];ps=1 if chart=='physical' else sg(z)
  if chart=='scaled' and l==b==0:
   assert all(p.eval(0)!=0 for p in P);r,N=exact(z);initializations+=1;pred.append((r,N));continue
  j=event_type(P,ab,regular);typ=['fold','U-axis','w-axis'][j] if j is not None else 'nonregular';events+=1
  if j is not None:
   try:
    co,signs,bits,attempt=certify(C[j],[CU,CW] if j==0 else [CW] if j==1 else [CU],P[j],ab);succ+=1;tries+=attempt;maxbits=max(maxbits,bits);r,N=update_counts(r,N,j,sg(D[j].eval(z))*co,signs,ps)
   except ValueError:mode='sample_fallback';fbs+=1;initializations+=1;r,N=exact(z)
   if j==0:
    assert abs(r-old[0])==2 and abs(N-old[1]) in (0,2);boundary=((r+old[0])//2,(N+old[1])//2)
   else:
    assert r==old[0] and abs(N-old[1])<=1;boundary=(r,min(N,old[1]))
  else:
   fbs+=1;mode='algebraic_fallback';initializations+=1;r,N=exact(z)
   if strict is None:strict=strict_mats(A[0],U,W)
   boundary=strict_count(strict,factor_at(E,ab),ab,ps)
  pred.append((r,N));ew.writerow([n,t,chart,str(ab),typ,str(boundary),str(old),str((r,N)),str(signs),mode,bits,attempt])
 lt=time.perf_counter()-st
 st=time.perf_counter();baseline=[cf([int_inertia(M,z) for M in A],z) for z in sp];ht=time.perf_counter()-st;assert baseline==pred
 st=time.perf_counter();base=[exact(z) for z in sp];et=time.perf_counter()-st;assert base==pred
 return [n,t,chart,len(sp),events,succ,tries,fbs,maxbits,initializations,bt,it,lt,ht,et]

if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser();p.add_argument('--min',type=int,default=1);p.add_argument('--max',type=int,default=5);p.add_argument('--t',default='1/10');p.add_argument('--chart',default='physical');p.add_argument('--out',default='direct');a=p.parse_args()
 with open(a.out+'_summary.csv','w') as f,open(a.out+'_events.csv','w') as g:
  wr=csv.writer(f);wr.writerow(['n','t','chart','cells','events','success','attempts','fallback','maxbits','initializations','build_s','isolation_s','direct_s','integer_sample_s','elimination_s']);ew=csv.writer(g);ew.writerow(['n','t','chart','event_box','type','boundary','left','right','coordinate_signs','mode','bits','attempts'])
  for n in range(a.min,a.max+1):
   print('start',n,flush=True);r=run_direct(n,S.Rational(a.t),a.chart,ew);wr.writerow(r);f.flush();g.flush();print(r,flush=True)
