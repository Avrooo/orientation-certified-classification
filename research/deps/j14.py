"""Matched one-parameter atlas, with compact rational samples and integrated rank fallback."""
from direct_count import *
from general_audit import strict_forms, rank_coeff, char_signature, strict_value
from anchored import certify
from sympy.core.cache import clear_cache
import itertools as it

def compact(a,b):
 for k in it.count():
  den=1<<k; num=int(S.floor(a*den))+1
  if num<b*den:return S.Rational(num,den)
def partition(E):
 ab=[q for q,m in boxes(E)] if E.degree()>0 else []
 while any(a[1]>=b[0] for a,b in zip(ab,ab[1:])):
  ab=[E.refine_root(*q,steps=4) if q[0]!=q[1] else q for q in ab]
 sp=[S.floor(ab[0][0])-1]+[compact(a[1],b[0]) for a,b in zip(ab,ab[1:])]+[S.ceiling(ab[-1][1])+1] if ab else [S.Integer(0)]
 return ab,sp

def generic(H,gs):
 fs=strict_forms(H,gs);E=norm(S.prod(rank_coeff(A) for A in fs));ab,sp=partition(E);p=len(gs)
 vs=[strict_value([int_inertia(A,z) for A in fs],p) for z in sp]
 ev=[strict_value([char_signature(A,E,q) for A in fs],p) for q in ab]
 return E,ab,sp,vs,ev

def regular_boundary(old,new,j):
 if j==0:
  assert abs(new[0]-old[0])==2 and abs(new[1]-old[1]) in (0,2)
  return tuple((a+b)//2 for a,b in zip(old,new))
 assert new[0]==old[0] and abs(new[1]-old[1])<=1
 return new[0],min(old[1],new[1])

def sweep(H,U,W,P,E,ab,sp,mode='direct',scaled=False):
 A=[H,H*U,H*W,H*U*W];h,ax,ay=P;D=list(map(primitive,[h,h*ax,h*ay]));P=list(map(primitive,P))
 regular=all(p.gcd(p.diff()).degree()==0 for p in P) and all(p.gcd(q).degree()==0 for p,q in it.combinations(P,2))
 val=lambda z:count_from([int_inertia(M,z) for M in A],z if scaled else 1)
 vals=[val(sp[0])];ev=[];stats={'local':0,'fallback':0,'attempts':0,'full':4}
 if mode=='direct':C=list(map(coeff,A[:3]));CU,CW=coeff(U),coeff(W)
 strict=None
 for i,q in enumerate(ab):
  z=sp[i+1];old=vals[-1];ps=sg(z) if scaled else 1
  if scaled and q==(0,0):vals.append(val(z));stats['full']+=4;ev.append(None);continue
  j=event_type(P,q,regular)
  if j is None:
   new=val(z);stats['full']+=4;stats['fallback']+=1
   if strict is None or scaled:strict=strict_forms(H,[U.scalarmul(K.convert(ps)),W.scalarmul(K.convert(ps))])
   bound=strict_value([char_signature(M,E,q) for M in strict],2)
  else:
   if mode=='direct':
    try:
     co,signs,bits,attempt=certify(C[j],[CU,CW] if j==0 else [CW] if j==1 else [CU],P[j],q)
     new=update_counts(*old,j,sg(D[j].eval(z))*co,signs,ps);stats['local']+=1;stats['attempts']+=attempt
    except ValueError:new=val(z);stats['full']+=4;stats['fallback']+=1
   else:new=val(z);stats['full']+=4
   bound=regular_boundary(old,new,j)
  vals.append(new);ev.append(bound)
 return vals,ev,stats

def hybrid(H,U,W):
 P=list(map(poly,[H.det(),U.det(),W.det()]))
 if any(p.is_zero for p in P):return 'rank',generic(H,[U,W])
 E=norm(S.prod(P));ab,sp=partition(E);vs,ev,stats=sweep(H,U,W,P,E,ab,sp)
 return 'regular',(E,ab,sp,vs,ev)

def rabi(n,t,chart,mode):
 st=time.perf_counter();(F,A,P,E,U,W),ts=physical_build(n,t) if chart=='physical' else fast_build2(n,t);build=time.perf_counter()-st
 st=time.perf_counter();ab,sp=partition(E);iso=time.perf_counter()-st
 st=time.perf_counter();vals,ev,stats=sweep(A[0],U,W,P,E,ab,sp,mode,chart=='scaled');cl=time.perf_counter()-st
 return dict(build=build,isolation=iso,classify=cl,total=build+iso+cl,cells=len(sp),events=sum(x is not None for x in ev),max_sample_bits=max(int(S.denom(z)).bit_length() for z in sp),**stats),(ab,sp,vals,ev)

if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser();p.add_argument('--max',type=int,default=5);p.add_argument('--min',type=int,default=2);p.add_argument('--reps',type=int,default=3);p.add_argument('--chart',default='physical');p.add_argument('--t',default='1/10');p.add_argument('--out',default='matched');a=p.parse_args();t=S.Rational(a.t)
 with open(a.out+'.csv','w') as f,open(a.out+'_cells.csv','w') as g:
  fields=['n','t','chart','rep','method','build','isolation','classify','total','cells','events','max_sample_bits','local','fallback','attempts','full'];wr=csv.DictWriter(f,fields);wr.writeheader();cw=csv.writer(g);cw.writerow(['n','t','chart','kind','parameter','real','admissible'])
  for n in range(a.min,a.max+1):
   ref=None
   for rep in range(a.reps):
    for mode in (['direct','sample'] if rep%2==0 else ['sample','direct']):
     clear_cache();res,atlas=rabi(n,t,a.chart,mode)
     if ref is None:
      ref=atlas;ab,sp,vs,es=atlas
      for z,v in zip(sp,vs):cw.writerow([n,t,a.chart,'sample',z,*v])
      for q,v in zip(ab,es):
       if v is not None:cw.writerow([n,t,a.chart,'event',q,*v])
      g.flush()
     else:assert ref==atlas,(n,mode)
     row=dict(n=n,t=t,chart=a.chart,rep=rep,method=mode,**res);wr.writerow(row);f.flush();print(row,flush=True)
