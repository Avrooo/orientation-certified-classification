"""Independent square two-parameter pencil; unchanged J14 core."""
from j14 import *
from sympy.polys.rings import ring
from sympy import kronecker_product as kron
from time import perf_counter

def build(r,s,c,v):
 B=S.diag(*[0,1,-1][:r]); C=c*S.diag(*[0,2,-2,3][:s]); I=S.eye(r); J=S.eye(s)
 A=S.diag(*[-2,1,3][:r])+d*S.diag(*[1,-1,2][:r]); Z=S.diag(*[2,-3,1,4][:s])+d*S.diag(*[-1,2,-2,1][:s])
 for i in range(r-1):A[i,i+1]=A[i+1,i]=1
 for i in range(s-1):Z[i,i+1]=Z[i+1,i]=v
 F=[S.expand((u*I+w*B+A).det()),S.expand((w*J+u*C+Z).det())]
 R,*_=ring('u,w,d',QQ);n=r+s-1
 U,W,bas=graded_quotient([R.from_expr(f) for f in F],n);assert U*W==W*U and len(bas)==r*s
 H,tr=trace_fast(F,U,W,bas,n);b=r*s
 P=[determinant_interp(M,D) for M,D in zip([H,U,W],[(n-1)*b,b,b])];assert not any(p.is_zero for p in P)
 E=norm(P[0]*P[1]*P[2]);return F,H,U,W,P,E,bas,(A,B,Z,C)

def operator(a):
 A,B,Z,C=a;I=S.eye(A.rows);J=S.eye(Z.rows);D0=kron(I,J)-kron(B,C);assert D0.det()!=0
 X=D0.inv()*(-kron(A,J)+kron(B,Z));Y=D0.inv()*(-kron(I,Z)+kron(A,C))
 return [DomainMatrix.from_Matrix(M).convert_to(K) for M in [X,Y]]

def independent_forms(X,Y,bas):
 b=X.shape[0];powers={(0,0):DomainMatrix.eye(b,K).to_dense()};trs={}
 def power(i,j):
  if (i,j) not in powers:powers[i,j]=power(i-1,j)*X if i else power(i,j-1)*Y
  return powers[i,j]
 def tr(i,j):
  if (i,j) not in trs:
   M=power(i,j).to_list();trs[i,j]=sum((M[k][k] for k in range(b)),K.zero)
  return trs[i,j]
 ds=[(int(S.degree(m,u)),int(S.degree(m,w))) for m in bas]
 return [DomainMatrix.from_list([[tr(i+k+a,j+l+e) for k,l in ds] for i,j in ds],K) for a,e in [(0,0),(1,0),(0,1),(1,1)]]

def run(r,s,c,v,tag,rep,wr,cw,aw):
 clear_cache();st=perf_counter();F,H,U,W,P,E,bas,matrices=build(r,s,c,v);bt=perf_counter()-st
 st=perf_counter();ab,sp=partition(E);iso=perf_counter()-st;out={}
 for mode in (['direct','sample'] if rep%2==0 else ['sample','direct']):
  st=perf_counter();vals,ev,stats=sweep(H,U,W,P,E,ab,sp,mode);dt=perf_counter()-st;out[mode]=(vals,ev)
  wr.writerow([tag,r,s,c,v,rep,mode,r*s,E.degree(),len(sp),len(ab),bt,iso,dt,bt+iso+dt,stats['local'],stats['fallback'],stats['attempts']]);print(tag,rep,mode,len(sp),round(bt+iso+dt,3),stats,flush=True)
 assert out['direct']==out['sample'];vals,ev=out['direct']
 if rep==0:
  X,Y=operator(matrices);assert X*Y==Y*X
  AA=independent_forms(X,Y,bas);assert AA==[H,H*U,H*W,H*U*W];assert list(map(poly,[X.det(),Y.det()]))==P[1:]
  for z,val in zip(sp,vals):
   el=physical_count(F,r+s-1,z);assert el==val,(tag,z,el,val)
   cw.writerow([tag,'interval',str(z),*val,'resultant'])
  for q,val in zip(ab,ev):cw.writerow([tag,'event',str(q),*val,'shared boundary formula'])
  aw.writerow([tag,len(sp),len(ab),'exact','exact',sum(a[0]!=b[0] for a,b in zip(vals,vals[1:])),sum(a[1]!=b[1] for a,b in zip(vals,vals[1:]))]);print('AUDIT',tag,len(sp),len(ab),flush=True)

if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser();p.add_argument('--case',default='all');p.add_argument('--reps',type=int,default=3);p.add_argument('--out',default='j15');a=p.parse_args()
 cases=[(2,2,1,1,'P22'),(2,3,1,1,'P23'),(3,3,1,1,'P33'),(2,3,S.Rational(3,2),2,'P23strong'),(3,3,S.Rational(1,3),1,'P33weak'),(3,4,1,1,'P34')]
 with open(a.out+'_timing.csv','w',buffering=1) as f,open(a.out+'_cells.csv','w',buffering=1) as g,open(a.out+'_audit.csv','w',buffering=1) as h:
  wr=csv.writer(f);cw=csv.writer(g);aw=csv.writer(h);wr.writerow(['case','r','s','coupling','variant','rep','method','B','event_degree','cells','events','build_s','isolate_s','class_s','total_s','local','fallback','attempts']);cw.writerow(['case','kind','parameter','real','admissible','audit']);aw.writerow(['case','intervals_verified','events_computed','operator_trace_identity','coordinate_norm_identity','real_count_changes','admissible_count_changes'])
  for r,s,c,v,tag in cases:
   if a.case not in ('all',tag):continue
   for rep in range(a.reps):run(r,s,c,v,tag,rep,wr,cw,aw)
