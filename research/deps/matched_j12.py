"""Paired event-only benchmark using identical matrices, event boxes and precision tiers."""
from verified_kernel import *
import verified_kernel as old, anchored as new
from statistics import median

def benchmark(n,chart,writer):
 t=S.Rational(1,10);(F,A,P,E,U,W),_=physical_build(n,t) if chart=='physical' else fast_build2(n,t)
 P=list(map(primitive,P));h,ax,ay=P;ib=boxes(E);C=list(map(coeff,A[:3]));CU,CW=coeff(U),coeff(W);records=[]
 for k,(ab,m) in enumerate(ib):
  if chart=='scaled' and ab==(0,0):continue
  j=event_type(P,ab,True);assert j is not None
  args=(C[j],[CU,CW] if j==0 else [CW] if j==1 else [CU],P[j],ab,(96,160,256,384));results={}
  for label,fn in ([('old',old.certify),('new',new.certify)] if k%2==0 else [('new',new.certify),('old',old.certify)]):
   st=time.perf_counter();v=fn(*args);results[label]=(*v,time.perf_counter()-st)
  a,b=results['old'],results['new'];assert a[:2]==b[:2];records.append([n,chart,k,j,a[2],b[2],a[3],b[3],a[4],b[4]]);writer.writerow(records[-1]);
 print(n, len(records),sum(v[6] for v in records),sum(v[7] for v in records),sum(v[8] for v in records),sum(v[9] for v in records),flush=True)
if __name__=='__main__':
 with open('paired_events.csv','w') as f:
  w=csv.writer(f);w.writerow(['n','chart','event','type','old_bits','new_bits','old_attempts','new_attempts','old_seconds','new_seconds']);benchmark(5,'physical',w);benchmark(6,'scaled',w)
